!@descr: the demands of refine3D's roles: a part's iteration and the master's iteration and native final reconstruction
! Every term is a size owned by the module that allocates it; these estimators only name and add them.
module simple_refine3D_demand
use, intrinsic :: iso_fortran_env, only: int64
use simple_parameters,             only: parameters
use simple_resource_demand,        only: demand, DEMAND_FIXED, DEMAND_PER_PTCL
implicit none

public :: refine3D_part_demand, refine3D_master_demand, refine3D_final_demand, plan_refine3D, admit_refine3D
public :: plan_cores, plan_allowed
private

contains

    ! a part's iteration: its matcher at a batch of batchsz over nptcls particles in nbatches batches at nthr
    ! threads, its pass buffer (records at the cropped box when l_records), its half of the reconstruction, and on
    ! the GPU route the resident references (with the observations kept on the card), the match's work in flight and
    ! the MLX cache limit (gpu_* bytes; 0 on the CPU route); l_card: the particles are prepared and inserted there
    subroutine refine3D_part_demand( params, nptcls, batchsz, nbatches, nthr, l_block, l_rows, l_records, &
        &gpu_resident, gpu_work, gpu_cache, held, l_card, d )
        use simple_defs,               only: MAXIMGBATCHSZ, OSMPL_PAD_FAC
        use simple_rec_insert_device,  only: rec_insert_work_bytes
        use simple_matcher_memory,     only: matcher_memory_terms, matcher_block_kernel_bytes, matcher_shiftmap_bytes
        use simple_matcher_ptcl_io,    only: imgbatch_bytes, pass_buffer_need_bytes
        use simple_stack_read_session, only: prefetch_held_bytes
        use simple_reconstructor,      only: reconstructor_accum_bytes, reconstructor_walk_bytes
        use simple_rec3D_exec,         only: rec_obs_batch_bytes
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: nptcls, batchsz, nbatches, nthr
        logical,           intent(in)    :: l_block, l_rows, l_records
        integer(int64),    intent(in)    :: gpu_resident, gpu_work, gpu_cache
        integer(int64),    intent(in)    :: held   ! what the process holds when its pass starts (project, builder)
        logical,           intent(in)    :: l_card ! the part's particles are prepared and inserted on the GPU
        class(demand),     intent(inout) :: d
        integer(int64) :: fixed, per_ptcl, npd
        integer        :: nhalf, nsym, buffer_box
        call d%new('part')
        if( held > 0_int64 ) call d%add_host('held at start', held, DEMAND_FIXED)
        call matcher_memory_terms(params, params%nspace * params%nstates, nptcls, nthr, 0, fixed, per_ptcl)
        call d%add_host('matcher context', fixed, DEMAND_FIXED)
        if( l_block ) call d%add_host('block kernel work', matcher_block_kernel_bytes(params, nthr), DEMAND_FIXED)
        call d%add_host('shift maps', matcher_shiftmap_bytes(params, nthr, l_rows), DEMAND_FIXED)
        call d%add_host('matcher batch', per_ptcl, DEMAND_PER_PTCL)
        buffer_box = params%box
        if( l_records ) buffer_box = params%box_crop
        call d%add_host('particle buffer', pass_buffer_need_bytes(buffer_box, nptcls, nptcls, l_records), DEMAND_FIXED)
        if( nbatches > 1 )then
            call d%add_host('prefetch window', &
                &prefetch_held_bytes(2_int64 * int(batchsz, int64) * 4_int64 * int(params%box, int64)**2), DEMAND_FIXED)
        endif
        ! the reconstruction holds one half at a time
        nhalf = (nptcls + 1) / 2
        nsym  = pgrp_nsym(trim(params%pgrp))
        call d%add_host('reconstruction image batch', imgbatch_bytes(params%box, MAXIMGBATCHSZ), DEMAND_FIXED)
        call d%add_host('reconstruction half', &
            &reconstructor_accum_bytes(params%box_crop, params%smpd_crop, nsym, nhalf), DEMAND_FIXED)
        if( l_card )then
            ! the insertion runs on the device: the host takes the finished half lattice, the device the lattice's work
            npd = int(OSMPL_PAD_FAC * params%box_crop, int64)
            call d%add_host('device half lattice', 12_int64 * (npd / 2_int64 + 1_int64) * npd * npd, DEMAND_FIXED)
            call d%add_device('GPU insertion', rec_insert_work_bytes(params%box_crop), DEMAND_FIXED)
        else
            call d%add_host('reconstruction walk', reconstructor_walk_bytes(params%box_crop, min(nhalf, MAXIMGBATCHSZ)), DEMAND_FIXED)
            call d%add_host('reconstruction planes', rec_obs_batch_bytes(params%box_crop, nthr), DEMAND_FIXED)
        endif
        if( gpu_resident > 0_int64 ) call d%add_device('GPU references', gpu_resident, DEMAND_FIXED)
        if( gpu_work     > 0_int64 ) call d%add_device('GPU work',       gpu_work,     DEMAND_FIXED)
        if( gpu_cache    > 0_int64 ) call d%add_device('MLX cache limit', gpu_cache,   DEMAND_FIXED)
        call d%set_threads(1, 0)
    end subroutine refine3D_part_demand

    ! the master's iteration at the cropped box: what the process already holds (held bytes: its project, builder and
    ! what earlier steps left), the reprojection model, the sigma2 commit of nptcls rows and the assembly of every
    ! state's halves; on the GPU route (l_gpu) the PCG device's allowance and cache instead of the host work vectors;
    ! trailing chains when l_trail
    subroutine refine3D_master_demand( params, nptcls, l_gpu, l_trail, held, d )
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: nptcls
        logical,           intent(in)    :: l_gpu, l_trail
        integer(int64),    intent(in)    :: held
        class(demand),     intent(inout) :: d
        call d%new('master')
        call d%add_host('held at start', held, DEMAND_FIXED)
        call add_reprojection(params, d)
        call add_sigma2(params, nptcls, d)
        call add_assembly(params, params%box_crop, params%smpd_crop, l_gpu, l_trail, d)
        call d%set_threads(1, 0)
    end subroutine refine3D_master_demand

    ! the master's native final reconstruction at the particles' box, beside what the process holds (held bytes)
    subroutine refine3D_final_demand( params, l_gpu, held, d )
        class(parameters), intent(in)    :: params
        logical,           intent(in)    :: l_gpu
        integer(int64),    intent(in)    :: held
        class(demand),     intent(inout) :: d
        call d%new('final')
        call d%add_host('held at start', held, DEMAND_FIXED)
        call add_assembly(params, params%box, params%smpd, l_gpu, .false., d)
        call d%set_threads(1, 0)
    end subroutine refine3D_final_demand

    ! the plan of a refine3D run on this node under the caps ncpus and ngpus of params, on the route its mlx key names
    subroutine plan_refine3D( params, plan )
        use simple_node,          only: node, allowance
        use simple_resource_plan, only: resource_plan
        class(parameters),    intent(in)    :: params
        class(resource_plan), intent(inout) :: plan
        type(node)      :: survey
        type(allowance) :: allowed
        call survey%new(look_gpu=looks_at_gpu(params))
        call allowed%new(survey, params%ncpus, params%ngpus)
        call plan_allowed(params, allowed, max(0_int64, survey%own_footprint_bytes()), .true., plan, survey%gpu_why_not())
        call allowed%kill
        call survey%kill
    end subroutine plan_refine3D

    ! a layout of this node's cores under the caps ncpus and ngpus of params with no memory demand: the lanes, threads
    ! and route of the steps whose memory another program owns
    subroutine plan_cores( params, plan )
        use simple_node,          only: node, allowance
        use simple_resource_plan, only: resource_plan
        class(parameters),    intent(in)    :: params
        class(resource_plan), intent(inout) :: plan
        type(node)      :: survey
        type(allowance) :: allowed
        call survey%new(look_gpu=looks_at_gpu(params))
        call allowed%new(survey, params%ncpus, params%ngpus)
        call plan_allowed(params, allowed, 0_int64, .false., plan, survey%gpu_why_not())
        call allowed%kill
        call survey%kill
    end subroutine plan_cores

    ! whether a plan looks at the node's GPU: the key asks for it, the caps leave one and the build has the route
    logical function looks_at_gpu( params )
        use simple_compute_route, only: gpu_route_built
        class(parameters), intent(in) :: params
        looks_at_gpu = trim(params%mlx) /= 'no' .and. params%ngpus /= 0 .and. gpu_route_built()
    end function looks_at_gpu

    ! The plan under an allowance whose master holds held bytes. The route is the mlx key's, for every lane: no the
    ! CPU; yes the GPU, and no plan where the allowance has none (why_no_gpu says why) or it holds no part; auto the
    ! GPU where the allowance has one that holds a part, the CPU otherwise. A lane's team is nthr where the command
    ! line gives it, the cores divided evenly over the lanes otherwise. The lanes are the most that fit, from one
    ! per team down. With l_demand they are charged a refine3D iteration, made anew at each lane count's team and
    ! particles per part; without, nothing
    subroutine plan_allowed( params, allowed, held, l_demand, plan, why_no_gpu )
        use simple_node,           only: allowance
        use simple_resource_plan,  only: resource_plan, most_lanes, PLAN_NO_GPU
        use simple_defs_resources, only: RES_SAFETY_PART, RES_SAFETY_MASTER, RES_PARTS_PER_LANE
        class(parameters),          intent(in)    :: params
        class(allowance),           intent(in)    :: allowed
        integer(int64),             intent(in)    :: held
        logical,                    intent(in)    :: l_demand
        class(resource_plan),       intent(inout) :: plan
        character(len=*), optional, intent(in)    :: why_no_gpu
        type(demand) :: part_cpu, part_gpu, master
        integer      :: nupd, nptcls_part, nlanes, nparts, team, lane_team
        logical      :: l_gpu, l_required
        l_required = trim(params%mlx) == 'yes'
        l_gpu      = trim(params%mlx) /= 'no' .and. allowed%gpus() > 0
        if( l_required .and. .not. l_gpu )then
            if( present(why_no_gpu) )then
                call plan%refuse(PLAN_NO_GPU, 'mlx=yes needs a GPU the run can use: '//why_no_gpu)
            else
                call plan%refuse(PLAN_NO_GPU, 'mlx=yes needs a GPU the run can use')
            endif
            return
        endif
        call part_cpu%new('part')
        call part_gpu%new('part')
        call master%new('master')
        team = 0
        if( .not. params%l_nthr_absent ) team = params%nthr
        nupd        = updated_ptcls(params)
        nptcls_part = max(1, params%nptcls)
        ! an allowance without a core
        if( most_lanes(allowed, team) < 1 ) call plan%new(allowed, 0, part_cpu, part_gpu, master, 1., 1., nptcls_part, l_gpu)
        do
            do nlanes = most_lanes(allowed, team), 1, -1
                if( l_demand )then
                    nparts      = RES_PARTS_PER_LANE * nlanes
                    nptcls_part = max(1, (nupd + nparts - 1) / nparts)
                    lane_team   = allowed%team(nlanes)
                    if( team > 0 ) lane_team = team
                    call planned_demands(params, nptcls_part, lane_team, l_gpu, held, part_cpu, part_gpu, master)
                endif
                call plan%new(allowed, nlanes, part_cpu, part_gpu, master, RES_SAFETY_PART, RES_SAFETY_MASTER, nptcls_part, &
                    &l_gpu, team)
                if( plan%fits() ) exit
            end do
            if( plan%fits() .or. .not. l_gpu .or. l_required ) exit
            ! mlx=auto and the GPU holds no part
            l_gpu = .false.
        end do
        call part_cpu%kill
        call part_gpu%kill
        call master%kill
    end subroutine plan_allowed

    ! the lanes an iteration admits against the node's headroom now, at the iteration's demands; 0 when none fits,
    ! with why naming the charged estimates, the headroom and the largest term
    integer function admit_refine3D( params, plan, why ) result( nadmitted )
        use simple_node,           only: node, allowance
        use simple_resource_plan,  only: resource_plan
        use simple_defs_resources, only: RES_SAFETY_PART, RES_SAFETY_MASTER
        class(parameters),             intent(in)    :: params
        class(resource_plan),          intent(inout) :: plan
        character(len=:), allocatable, intent(out)   :: why
        type(node)      :: survey
        type(allowance) :: allowed
        type(demand)    :: part_cpu, part_gpu, master
        integer         :: nptcls_part
        call survey%new(look_gpu=.false.)
        call allowed%new(survey, params%ncpus, 0)
        nptcls_part = max(1, (updated_ptcls(params) + plan%parts() - 1) / max(1, plan%parts()))
        call planned_demands(params, nptcls_part, plan%lane_threads(), plan%on_gpu(), max(0_int64, survey%own_footprint_bytes()), &
            &part_cpu, part_gpu, master)
        nadmitted = plan%admit(allowed%host_bytes(), part_cpu, part_gpu, master, RES_SAFETY_PART, RES_SAFETY_MASTER)
        why = ''
        if( nadmitted < 1 ) why = 'no lane fits the headroom of '//gb_str(allowed%host_bytes())//' GB: a part needs '// &
            &gb_str(part_cpu%host_bytes(plan%batch_size(), plan%lane_threads()))//' GB ('// &
            &part_cpu%largest_term(plan%batch_size(), plan%lane_threads())//' the largest term), the master '// &
            &gb_str(master%host_bytes(0, plan%master_threads()))//' GB'
        call part_cpu%kill
        call part_gpu%kill
        call master%kill
        call allowed%kill
        call survey%kill
    end function admit_refine3D

    ! a part's demand on a CPU lane and on a GPU lane (the CPU lane's again where the run has no GPU, l_gpu false) at
    ! nptcls_part particles and team threads, and the master's, for the plan
    subroutine planned_demands( params, nptcls_part, team, l_gpu, held, part_cpu, part_gpu, master )
        use simple_defs,               only: BATCHTHRSZ
        use simple_math_ft,            only: fdim
        use simple_polarft_calc,       only: polarft_refs_bytes, match_work_bytes
        use simple_eul_prob_tab_utils, only: disk_radius_px
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: nptcls_part, team
        logical,           intent(in)    :: l_gpu
        integer(int64),    intent(in)    :: held
        class(demand),     intent(inout) :: part_cpu, part_gpu, master
        integer(int64) :: resident, work
        integer        :: batch, nbatches
        logical        :: l_neigh
        batch    = max(1, min(nptcls_part, team * BATCHTHRSZ))
        nbatches = (nptcls_part + batch - 1) / batch
        l_neigh  = trim(params%refine) == 'prob_neigh'
        resident = 0_int64
        work     = 0_int64
        call refine3D_part_demand(params, nptcls_part, batch, nbatches, team, .not. l_neigh, .not. l_neigh, &
            &params%box_crop < params%box, resident, work, 0_int64, 0_int64, .false., part_cpu)
        if( l_gpu )then
            ! the device holds the reference bank in both of its forms and a match's work in flight, both on the band
            ! the bank is made for
            resident = 2_int64 * polarft_refs_bytes(params%pftsz, max(1, params%kfromto(1)), params%box_crop, &
                &params%nspace * params%nstates)
            work     = match_work_bytes(params%pftsz, [max(1, params%kfromto(1)), fdim(params%box_crop) - 1], params%box,&
                &params%box_crop, params%msk_crop, params%trs, disk_radius_px(params%shift_sigma, params%smpd, params%box),&
                &params%nspace, params%nstates)
        endif
        ! a GPU part prepares and inserts on the card: no records on the host
        call refine3D_part_demand(params, nptcls_part, batch, nbatches, team, .not. l_neigh, .not. l_neigh, &
            &params%box_crop < params%box .and. .not. l_gpu, resident, work, 0_int64, 0_int64, l_gpu, part_gpu)
        call refine3D_master_demand(params, params%nptcls, l_gpu, params%l_trail_rec, held, master)
    end subroutine planned_demands

    ! the particles an iteration updates
    integer function updated_ptcls( params )
        class(parameters), intent(in) :: params
        updated_ptcls = params%nptcls
        if( params%l_update_frac ) updated_ptcls = max(1, nint(params%update_frac * real(params%nptcls)))
    end function updated_ptcls

    ! bytes in GB of 10^9, one decimal
    function gb_str( nbytes ) result( str )
        integer(int64), intent(in) :: nbytes
        character(len=:), allocatable :: str
        character(len=16) :: buf
        write(buf,'(f0.1)') real(nbytes) / 1.e9
        str = trim(buf)
        if( str(1:1) == '.' ) str = '0'//str
    end function gb_str

    ! the reference bank of every state's projections and the even and odd reference volumes with one padded
    ! volume and its expanded transform while a state is projected
    subroutine add_reprojection( params, d )
        use simple_polarft_calc, only: polarft_refs_bytes
        use simple_defs,         only: OSMPL_PAD_FAC
        class(parameters), intent(in)    :: params
        class(demand),     intent(inout) :: d
        integer(int64) :: vol, pad
        call d%add_host('reference bank', polarft_refs_bytes(params%pftsz, params%kfromto(1), params%box_crop, &
            &params%nspace * params%nstates), DEMAND_FIXED)
        vol = volume_bytes(params%box_crop)
        pad = volume_bytes(OSMPL_PAD_FAC * params%box_crop)
        call d%add_host('reference volumes', 2_int64 * vol, DEMAND_FIXED)
        call d%add_host('padded reference volume', 2_int64 * pad, DEMAND_FIXED)
    end subroutine add_reprojection

    ! the sigma2 commit over the band's shells and nptcls rows
    subroutine add_sigma2( params, nptcls, d )
        use simple_sigma2_state, only: sigma2_commit_bytes
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: nptcls
        class(demand),     intent(inout) :: d
        call d%add_host('sigma2 commit', sigma2_commit_bytes(params%box / 2, params%kfromto(2) - params%kfromto(1) + 1, &
            &params%nptcls, nptcls), DEMAND_FIXED)
    end subroutine add_sigma2

    ! both halves of every state at the box: the reduced accumulators, the finalized half (kernel, kept right-hand
    ! side), the solution and its closed form and on the host route the PCG work vectors; the trailing chain's halves
    subroutine add_assembly( params, box, smpd, l_gpu, l_trail, d )
        use simple_reconstructor,   only: reconstructor_accum_bytes, reconstructor_finalized_bytes
        use simple_pcg_solver,      only: pcg_host_bytes
        use simple_rec_trail_store, only: rec_trail_half_bytes
        use simple_defs,            only: OSMPL_PAD_FAC
        use simple_defs_volume,     only: REC_FFT_PEAK_BYTES, REC_CACHE_SETS
        class(parameters), intent(in)    :: params
        integer,           intent(in)    :: box
        real,              intent(in)    :: smpd
        logical,           intent(in)    :: l_gpu, l_trail
        class(demand),     intent(inout) :: d
        integer(int64) :: nhalves, nvox, padvox
        integer        :: nsym
        nhalves = 2_int64 * int(max(1, params%nstates), int64)
        nsym    = pgrp_nsym(trim(params%pgrp))
        nvox    = int(box, int64)**3
        call d%add_host('accumulators', nhalves * reconstructor_accum_bytes(box, smpd, nsym, 0), DEMAND_FIXED)
        call d%add_host('finalized halves', nhalves * reconstructor_finalized_bytes(box, smpd, nsym, 0, .true., .true.), &
            &DEMAND_FIXED)
        call d%add_host('solutions', nhalves * 8_int64 * nvox, DEMAND_FIXED)
        if( l_trail ) call d%add_host('trailing chain', nhalves * rec_trail_half_bytes(box, smpd), DEMAND_FIXED)
        if( l_gpu )then
            ! the device solves the halves in turn: one padded working set and its cache
            padvox = int(OSMPL_PAD_FAC * box, int64)**3
            call d%add_device('PCG device', REC_FFT_PEAK_BYTES * padvox, DEMAND_FIXED)
            call d%add_device('PCG MLX cache', REC_CACHE_SETS * REC_FFT_PEAK_BYTES * padvox, DEMAND_FIXED)
        else
            call d%add_host('PCG work vectors', nhalves * pcg_host_bytes(int(nvox)), DEMAND_FIXED)
        endif
    end subroutine add_assembly

    ! the in-place transform buffer of a volume at the box
    integer(int64) function volume_bytes( box )
        integer, intent(in) :: box
        volume_bytes = 8_int64 * int(box / 2 + 1, int64) * int(box, int64)**2
    end function volume_bytes

    ! the point group's operators
    integer function pgrp_nsym( pgrp )
        use simple_sym, only: sym
        character(len=*), intent(in) :: pgrp
        type(sym) :: s
        call s%new(pgrp)
        pgrp_nsym = s%get_nsym()
        call s%kill
    end function pgrp_nsym

end module simple_refine3D_demand
