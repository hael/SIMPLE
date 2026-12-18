!@descr: a matcher pass's use of the GPU: its route, its budget, its traffic, and which of its steps run on the card
! One object a pass. It looks at the node when the key asks for the GPU, takes this part's share of the device,
! makes the devices of the steps that have a GPU form and hands each to the calculator that owns the step. The
! route, the budget and the traffic outlive those calculators; the pass's record is written from them.
module simple_matcher_gpu_pass
use, intrinsic :: iso_fortran_env,   only: int64
use simple_defs,                     only: dp, logfhandle
use simple_error,                    only: simple_exception
use simple_allocation_record,        only: allocation_record
use simple_builder,                  only: builder
use simple_compute_route,            only: compute_route, gpu_route_built
use simple_eul_prob_fill_flow,       only: eul_prob_fill_flow
use simple_eul_prob_tab,             only: eul_prob_tab, eul_prob_fill_base
use simple_eul_prob_tab_neigh,       only: eul_prob_tab_neigh
use simple_gpu_budget,               only: gpu_budget
use simple_gpu_device,               only: gpu_device
use simple_gpu_traffic,              only: gpu_traffic, GPU_START_LOOK
use simple_matcher_gpu_ptcls,        only: gpu_ptcl_flow
use simple_parameters,               only: parameters
use simple_pftc_device,              only: pftc_match_device
use simple_pftc_device_factory,      only: make_pftc_match_device
use simple_pftc_view_device,         only: pftc_view_device
use simple_pftc_view_device_factory, only: make_pftc_view_device
use simple_timer,                    only: timer_int_kind, tic, toc
implicit none

public :: matcher_gpu_pass
private
#include "simple_local_flags.inc"

type :: matcher_gpu_pass
    type(compute_route)               :: route                 ! CPU or GPU for the pass's steps that have both
    type(gpu_budget)                  :: budget                ! this part's share of the GPU (GPU route)
    type(gpu_traffic)                 :: traffic               ! what crossed to the GPU and back in this pass
    integer(int64)                    :: resident = 0_int64    ! the devices' resident bytes once their passes are loaded
    logical                           :: l_match  = .false.    ! the table's match runs on the card
    logical                           :: l_view   = .false.    ! the continuous view solves' cost runs on the card
    class(gpu_ptcl_flow), allocatable :: ptcls                 ! allocated: the pass's particles are prepared and inserted on the card
    integer(int64)                    :: kept_bytes = 0_int64  ! the observations the pass kept on the card at its insertion
    integer                           :: kept_batches = 0, kept_refused = 0 ! the batches that kept theirs, and those without room
    logical                           :: l_particles = .false. ! the pass's particles were prepared and inserted on the card
  contains
    procedure :: new
    procedure :: load_match
    procedure :: load_particles
    procedure :: drop_particles
    procedure :: note_resident
    procedure :: on_gpu
    procedure :: kill
end type matcher_gpu_pass

contains

    ! The route of a pass and, on the GPU route, the devices of its steps: l_match the dense table's match (the
    ! polar calculator adopts the matching device), l_view the view solves' cost (the view calculator adopts its
    ! device and loads its references). After the calculators are made, before the references are memoised. The
    ! route is the mlx key's; a planned part (alloc) shares the device with the lanes admitted, any other with the
    ! parts that run at once
    subroutine new( self, params, build, l_match, l_view, alloc )
        class(matcher_gpu_pass),  target,   intent(inout) :: self
        class(parameters),                  intent(in)    :: params
        class(builder),                     intent(inout) :: build
        logical,                            intent(in)    :: l_match, l_view
        class(allocation_record), optional, intent(in)    :: alloc
        class(pftc_match_device), allocatable :: match_device
        class(pftc_view_device),  allocatable :: view_device
        type(gpu_device) :: gpu
        character(len=:), allocatable :: message, kernel_cache
        integer(timer_int_kind) :: t_look
        integer                 :: status
        call self%kill
        call self%traffic%new
        call self%route%new(trim(params%mlx), gpu_route_built())
        kernel_cache = ''
        if( .not. (l_match .or. l_view) )then
            if( self%route%needs_look() ) call self%route%no_gpu_form('this pass')
            return
        endif
        if( self%route%needs_look() )then
            t_look = tic()
            call gpu%new
            call self%traffic%called_by_look(gpu%library_calls())
            ! the match and the view cost on the device are custom kernels
            call self%route%look(gpu%is_usable(), gpu%has_kernels(), .true., gpu%why_not())
            call self%traffic%add_startup(GPU_START_LOOK, real(toc(t_look), dp))
            kernel_cache = gpu%kernel_cache_line()
            if( self%route%on_gpu() )then
                if( present(alloc) )then
                    call self%budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), max(1, alloc%gpu_lanes()), &
                        &gpu%shares_host_memory())
                    call self%budget%cap_cache(alloc%cache_bytes())
                else
                    ! the command line's parts: as many share the device as run at once
                    call self%budget%new(gpu%memory_bytes(), gpu%largest_buffer_bytes(), &
                        &max(1, min(params%nparts, params%ncunits)), gpu%shares_host_memory())
                endif
                status = 0
                if( l_view )then
                    call make_pftc_view_device(self%budget, self%traffic, view_device, status, message)
                    if( status == 0 ) call build%pcont%adopt_device(view_device, self%route%required(), status, message)
                    self%l_view = status == 0
                endif
                if( l_match .and. status == 0 )then
                    call make_pftc_match_device(self%budget, self%traffic, match_device, status, message)
                    if( status == 0 ) call build%pftc%adopt_matcher(match_device)
                    self%l_match = status == 0
                endif
                if( status /= 0 )then
                    call self%route%fall_back(message)
                    self%l_match = .false.
                    self%l_view  = .false.
                endif
                ! the particles go where the table is matched: nothing of them comes back to a host table
                if( self%l_match ) call self%load_particles(params, build)
            endif
            call gpu%kill
        endif
        if( self%route%refused() ) THROW_HARD(self%route%why())
        write(logfhandle,'(A)') '>>> COMPUTE ROUTE    '//self%route%describe()
        if( self%route%on_gpu() )then
            write(logfhandle,'(A)') '>>> GPU BUDGET       '//self%budget%describe()
            if( len(kernel_cache) > 0 ) write(logfhandle,'(A)') '>>> GPU KERNEL CACHE '//kernel_cache
        endif
    end subroutine new

    ! The pass's particles on the card where its table is matched there: the preparation's and the insertion's
    ! devices made and loaded with the calculator's rings and the builder's masks. A refusal leaves the host's
    ! preparation and insertion, with its reason in the log, or stops where the key requires the GPU
    subroutine load_particles( self, params, build )
        class(matcher_gpu_pass), target, intent(inout) :: self
        class(parameters),               intent(in)    :: params
        class(builder),                  intent(inout) :: build
        character(len=:), allocatable :: message
        real,             allocatable :: rings(:,:,:)
        integer :: status, pdim(3), k, p
        if( trim(params%oritype) /= 'ptcl3D' .or. params%l_cart_refine ) return
        allocate(gpu_ptcl_flow :: self%ptcls)
        call self%ptcls%new(self%budget, self%traffic, status, message)
        if( status == 0 )then
            pdim = build%pftc%get_pdim_interp()
            allocate(rings(2,pdim(1),pdim(3)-pdim(2)+1))
            do k = pdim(2), pdim(3)
                do p = 1, pdim(1)
                    rings(:,p,k-pdim(2)+1) = build%pftc%get_coord(p, k)
                enddo
            enddo
            call self%ptcls%load(params, build, pdim(2), rings, status, message)
        endif
        self%l_particles = status == 0
        if( status /= 0 )then
            call self%ptcls%kill
            deallocate(self%ptcls)
            if( self%route%required() ) THROW_HARD('the particles'' devices refused the pass: '//message)
            write(logfhandle,'(A)') '>>> PARTICLES ON THE HOST: '//message
        endif
    end subroutine load_particles

    ! the particles' devices released with what they kept: the pass's insertion is done
    subroutine drop_particles( self )
        class(matcher_gpu_pass), intent(inout) :: self
        if( .not. allocated(self%ptcls) ) return
        call self%ptcls%kept_count(self%kept_batches, self%kept_refused, self%kept_bytes)
        ! what stayed on the device beside the references counts as resident in the record
        self%resident = max(self%resident, self%budget%resident_bytes())
        call self%ptcls%kill
        deallocate(self%ptcls)
    end subroutine drop_particles

    ! The table's pass loaded on the matching device, once the iteration's model is set: the dense table's fill
    ! made the device's, the neighbourhood table told to fill there. A refused load stops where the key requires
    ! the GPU; otherwise the calculator drops its device and the table keeps the host's fill
    subroutine load_match( self, build, tab )
        class(matcher_gpu_pass), intent(inout) :: self
        class(builder),          intent(inout) :: build
        class(eul_prob_tab),     intent(inout) :: tab
        class(eul_prob_fill_base), allocatable :: fill
        character(len=:),          allocatable :: message, route
        integer :: status
        if( .not. self%l_match ) return
        select type( tab )
            class is( eul_prob_tab_neigh )
                call tab%load_match(status, message)
                route = 'the neighbourhood table on the matching device'
            class default
                allocate(eul_prob_fill_flow :: fill)
                select type( fill )
                    type is( eul_prob_fill_flow )
                        call fill%load(tab, status, message)
                end select
                if( status == 0 )then
                    route = fill%route_name()
                    call tab%set_fill(fill)
                else
                    deallocate(fill)
                endif
        end select
        if( status == 0 )then
            write(logfhandle,'(A)') '>>> GPU DEVICE       '//build%pftc%describe_matcher()
            write(logfhandle,'(A)') '>>> FILL ROUTE       '//route
            call self%note_resident
            return
        endif
        message = 'the matching device refused the pass: '//message
        if( self%route%required() ) THROW_HARD(message)
        call build%pftc%drop_matcher
        self%l_match = .false.
        if( .not. self%l_view ) call self%route%fall_back(message)
        write(logfhandle,'(A)') '>>> COMPUTE ROUTE    '//self%route%describe()
    end subroutine load_match

    ! the devices' resident bytes now, kept for the pass's record
    subroutine note_resident( self )
        class(matcher_gpu_pass), intent(inout) :: self
        if( self%route%on_gpu() ) self%resident = max(self%resident, self%budget%resident_bytes())
    end subroutine note_resident

    logical function on_gpu( self )
        class(matcher_gpu_pass), intent(in) :: self
        on_gpu = self%route%on_gpu()
    end function on_gpu

    subroutine kill( self )
        class(matcher_gpu_pass), intent(inout) :: self
        call self%budget%kill
        self%resident = 0_int64
        self%l_match  = .false.
        self%l_view   = .false.
        call self%drop_particles
    end subroutine kill

end module simple_matcher_gpu_pass
