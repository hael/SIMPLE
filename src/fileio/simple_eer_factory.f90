!@descr: for eer movie format i/o
module simple_eer_factory
use simple_core_module_api
use simple_tifflib, only: TIFFAllocateStripBuffer, TIFFClose, TIFFfree, TIFFGetCompression, &
    TIFFGetLength, TIFFGetWidth, TIFFMuteWarnings, TIFFNumDirectories, TIFFNumberOfStrips, &
    TIFFOpen, TIFFRawStripSizer, TIFFReadRawStrip, TIFFSetDirectory, TIFFUnMuteWarnings
use simple_image,   only: image
implicit none

public :: eer_decoder
private
#include "simple_local_flags.inc"

integer,         parameter :: EER_IMAGE_WIDTH          = 4096
integer,         parameter :: EER_IMAGE_HEIGHT         = 4096
integer,         parameter :: EER_IMAGE_PIXELS         = EER_IMAGE_WIDTH * EER_IMAGE_HEIGHT
integer,         parameter :: TIFF_COMPRESSION_EER8bit = 65000
integer,         parameter :: TIFF_COMPRESSION_EER7bit = 65001
integer,         parameter :: EER_BYTE_MASK            = 255
integer,         parameter :: EER_XMASK                = EER_IMAGE_WIDTH - 1
integer,         parameter :: EER_YSHIFT               = 12
integer,         parameter :: EER_7BIT_SKIP            = 127
integer,         parameter :: EER_SYMBOL_XOR           = 10
integer,         parameter :: EER_8K_XMASK             = 2
integer,         parameter :: EER_8K_YMASK             = 8
integer,         parameter :: EER_8K_SCALE             = 1
integer,         parameter :: EER_8K_XSHIFT            = 1
integer,         parameter :: EER_8K_YSHIFT            = 3
integer,         parameter :: EER_16K_XMASK            = 3
integer,         parameter :: EER_16K_YMASK            = 12
integer,         parameter :: EER_16K_SCALE            = 2
integer,         parameter :: EER_16K_YSHIFT           = 2
integer(kind=2), parameter :: one2                     = int(1,kind=2)
integer(kind=8), parameter :: EER_7BIT_MASK8           = int(127,kind=8)
integer(kind=8), parameter :: EER_SYMBOL_MASK8         = int(15,kind=8)

type eer_decoder
    private
    type(c_ptr)                  :: fhandle = c_null_ptr          !< File handle
    type(string)                 :: fname                         !< File name
    integer(kind=1), allocatable :: raw_bytes(:)                  !< parsed raw bytes
    integer(kind=8), allocatable :: frames_start(:), frames_sz(:) !< temporal dimensions
    real                         :: smpd   = 0.                   !< physical pixel size
    real                         :: osmpd  = 0.                   !< output pixel size
    integer(kind=8)              :: filesz = 0                    !< file size, upper bound to # of electrons
    integer                      :: nx, ny        = 0             !< base dimensions
    integer                      :: onx, ony      = 0             !< physical output dimensions
    integer                      :: upsampling    = 1             !< desired sampling: 1=4K, 2=8K
    integer                      :: nframes       = 0             !< # of frames
    integer(kind=8)              :: nmax_el       = 0             !< max # of electrons
    logical                      :: l_hasbeenread = .false.       !< whether file has been parsed
    logical                      :: l_7bit        = .false.       !< compression
    logical                      :: l_exists      = .false.       !< whether object exists
  contains
    ! Constructor
    procedure          :: new
    procedure, private :: read
    ! Doers
    procedure          :: decode
    procedure          :: decode_frames
    procedure          :: prep_gainref
    ! Setter
    procedure          :: set_dims
    ! Getter
    procedure          :: get_nframes
    procedure          :: get_ldim
    procedure          :: get_smpd_out
    procedure          :: get_smpd
    ! Destructor
    procedure          :: kill
end type eer_decoder

contains

    !>  Constructor & parsing
    subroutine new( self, fname, smpd, upsampling)
        class(eer_decoder), intent(inout) :: self
        class(string),      intent(in)    :: fname
        real,               intent(in)    :: smpd ! always refers to physical pixel size
        integer,            intent(in)    :: upsampling
        integer :: compression
        call self%kill
        if( .not.file_exists(fname) ) THROW_HARD('File could not be found: '//fname%to_char())
        self%fname = fname
        inquire(file=self%fname%to_char(),size=self%filesz)
        ! open
        call TIFFMuteWarnings
        self%fhandle = TIFFOpen(to_cstring(self%fname%to_char()),to_cstring('r'))
        call TIFFUnMuteWarnings
        ! header
        self%nx      = TIFFGetWidth(self%fhandle)
        self%ny      = TIFFGetLength(self%fhandle)
        compression  = TIFFGetCompression(self%fhandle)
        self%nframes = TIFFNumDirectories(self%fhandle)
        ! dimensions & sampling
        if( self%nx /= EER_IMAGE_WIDTH ) THROW_HARD('Invalid width: '//int2str(self%nx))
        if( self%ny /= EER_IMAGE_HEIGHT )THROW_HARD('Invalid height: '//int2str(self%nx))
        if( self%nframes < 1 ) THROW_HARD('Invalid # of frames: '//int2str(self%nframes))
        self%smpd = smpd
        call self%set_dims(upsampling)
        ! Compression
        select case(compression)
            case(TIFF_COMPRESSION_EER8bit)
                self%l_7bit = .false.
            case(TIFF_COMPRESSION_EER7bit)
                self%l_7bit = .true.
            case DEFAULT
                THROW_HARD('Invalid compression')
        end select
        ! final  init
        allocate(self%frames_start(0:self%nframes-1),self%frames_sz(0:self%nframes-1), source=int(0,kind=8))
        self%l_hasbeenread = .false.
        self%l_exists = .true.
        call self%read
    end subroutine new

    !>  Parse & store raw bytes
    subroutine read( self )
        class(eer_decoder), intent(inout) :: self
        integer(kind=1), pointer :: byte_array8(:)
        type(c_ptr)     :: stripbuffer_ptr
        integer(kind=8) :: pos, stripsz8
        integer         :: iframe, iostat, nstrips, istrip, stripsz, nbytes
        stripbuffer_ptr = TIFFAllocateStripBuffer(self%fhandle)
        call TIFFMuteWarnings
        allocate(self%raw_bytes(0:self%filesz-1), source=int(0,kind=1))
        pos = int(0,kind=8)
        do iframe = 0,self%nframes-1
            iostat  = TIFFSetDirectory(self%fhandle, int(iframe,kind=c_int16_t))
            nstrips = TIFFNumberOfStrips(self%fhandle)
            self%frames_start(iframe) = pos
            self%frames_sz(iframe)    = int(0,kind=8)
            do istrip = 0,nstrips-1
                stripsz  = TIFFRawStripSizer(self%fhandle, istrip)
                stripsz8 = int(stripsz,kind=8)
                nbytes   = TIFFReadRawStrip(self%fhandle, istrip, stripbuffer_ptr, stripsz)
                call c_f_pointer(stripbuffer_ptr, byte_array8, [nbytes])
                self%raw_bytes(pos:pos+nbytes-1) = byte_array8(:)
                pos = pos + stripsz8
                self%frames_sz(iframe) = self%frames_sz(iframe) + stripsz8
            enddo
        enddo
        call TIFFUnMuteWarnings
        self%nmax_el = maxval(self%frames_sz)
        iostat = TIFFfree(stripbuffer_ptr)
        call TIFFClose(self%fhandle)
        nullify(byte_array8)
        self%l_hasbeenread = .true.
    end subroutine

    !>  reset sampling, output dimensions & pixel size
    subroutine set_dims( self, upsampling )
        class(eer_decoder), intent(inout) :: self
        integer,            intent(in)    :: upsampling
        select case(upsampling)
            case(1)
                self%onx   = self%nx
                self%ony   = self%ny
                self%osmpd = self%smpd
            case(2)
                self%onx   = 2 * self%nx
                self%ony   = 2 * self%ny
                self%osmpd = self%smpd / 2.
            case(3)
                self%onx   = 4 * self%nx
                self%ony   = 4 * self%ny
                self%osmpd = self%smpd / 4.
            case DEFAULT
                THROW_HARD('Invalid upsampling: '//int2str(upsampling))
        end select
        self%upsampling = upsampling
    end subroutine set_dims

    subroutine decode( self, imgs, fraction, frames_range )
        class(eer_decoder), intent(in)    :: self
        class(image),       intent(inout) :: imgs(:)
        integer,            intent(in)    :: fraction
        integer, optional,  intent(in)    :: frames_range(2)
        integer :: i,nimgs, from, to
        if( .not.self%l_exists ) THROW_HARD('EER decoder object has not been instantiated! decode')
        nimgs  = size(imgs)
        if( nimgs*fraction > self%nframes )then
            THROW_HARD('EER fraction is too large! decode')
        endif
        if( present(frames_range) )then
            from = frames_range(1)
            to   = frames_range(2)
        else
            from = 1
            to   = nimgs
        endif
        if( to > nimgs ) THROW_HARD('Invalid frame range 1; decode')
        if( (from < 1) .or. (from > to) ) THROW_HARD('Invalid frame range 2; decode')
        ! the last overhanging raw frames (and most dose-damaged) are simply abandoned
        !$omp parallel do default(shared) private(i) proc_bind(close) schedule(static)
        do i = from,to
            call imgs(i)%kill
            call self%decode_frames(imgs(i), (i-1)*fraction+1, i*fraction)
        enddo
        !$omp end parallel do
    end subroutine decode

    subroutine decode_frames( self, img, istart, iend )
        class(eer_decoder), intent(in)    :: self
        class(image),       intent(inout) :: img
        integer,            intent(in)    :: istart, iend ! base 1
        integer(kind=2) :: imat(self%onx,self%ony,1)
        integer(kind=8) :: frame_start, frame_end
        integer         :: iframe
        if( .not.self%l_exists ) THROW_HARD('EER decoder object has not been instantiated!')
        if( .not.self%l_hasbeenread ) THROW_HARD('File needs be read prior to decoding!')
        imat = int(0,kind=2)
        if( self%l_7bit )then
            select case(self%upsampling)
                case(1)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        call decode_frame_7bit_4k(self%raw_bytes, frame_start, imat)
                    enddo
                case(2)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        call decode_frame_7bit_8k(self%raw_bytes, frame_start, imat)
                    enddo
                case(3)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        call decode_frame_7bit_16k(self%raw_bytes, frame_start, imat)
                    enddo
            end select
        else
            select case(self%upsampling)
                case(1)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        frame_end   = frame_start + self%frames_sz(iframe)
                        call decode_frame_8bit_4k(self%raw_bytes, frame_start, frame_end, imat)
                    enddo
                case(2)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        frame_end   = frame_start + self%frames_sz(iframe)
                        call decode_frame_8bit_8k(self%raw_bytes, frame_start, frame_end, imat)
                    enddo
                case(3)
                    do iframe = istart-1,iend-1
                        frame_start = self%frames_start(iframe)
                        frame_end   = frame_start + self%frames_sz(iframe)
                        call decode_frame_8bit_16k(self%raw_bytes, frame_start, frame_end, imat)
                    enddo
            end select
        endif
        ! generate image
        call img%new([self%onx,self%ony,1], self%osmpd, wthreads=.false.)
        call img%set_rmat(real(imat), .false.)
    end subroutine decode_frames

    subroutine decode_frame_7bit_4k( raw_bytes, frame_start, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos, first_byte, chunk
        integer         :: p1, p2, bit_pos, pos_el, x, y, px, py, b0, b1, b2, b3
        pos     = frame_start
        pos_el  = 0
        bit_pos = 0
        do while( .true. )
            first_byte = pos + shiftr(bit_pos,3)
            b0 = iand(int(raw_bytes(first_byte)),   EER_BYTE_MASK)
            b1 = iand(int(raw_bytes(first_byte+1)), EER_BYTE_MASK)
            b2 = iand(int(raw_bytes(first_byte+2)), EER_BYTE_MASK)
            b3 = iand(int(raw_bytes(first_byte+3)), EER_BYTE_MASK)
            chunk = int(b0, kind=8)             &
                  + shiftl(int(b1, kind=8),  8) &
                  + shiftl(int(b2, kind=8), 16) &
                  + shiftl(int(b3, kind=8), 24)
            chunk = shiftr(chunk, iand(bit_pos, 7))
            p1 = int(iand(chunk, EER_7BIT_MASK8))
            p2 = int(iand(shiftr(chunk, 11), EER_7BIT_MASK8))
            ! First electron
            bit_pos = bit_pos + 7
            pos_el  = pos_el  + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 11
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = px + 1
            y  = py + 1
            imat(x,y,1) = imat(x,y,1) + one2
            ! Second electron
            pos_el = pos_el  + p2 + 1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 4
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = px + 1
            y  = py + 1
            imat(x,y,1) = imat(x,y,1) + one2
            pos_el = pos_el  + 1
        enddo
    end subroutine decode_frame_7bit_4k

    subroutine decode_frame_7bit_8k( raw_bytes, frame_start, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos, first_byte, chunk
        integer         :: p1,s1,p2,s2, bit_pos, pos_el, x, y, px, py, b0, b1, b2, b3
        pos     = frame_start
        pos_el  = 0
        bit_pos = 0
        do while( .true. )
            first_byte = pos + shiftr(bit_pos,3)
            b0 = iand(int(raw_bytes(first_byte)),   EER_BYTE_MASK)
            b1 = iand(int(raw_bytes(first_byte+1)), EER_BYTE_MASK)
            b2 = iand(int(raw_bytes(first_byte+2)), EER_BYTE_MASK)
            b3 = iand(int(raw_bytes(first_byte+3)), EER_BYTE_MASK)
            chunk = int(b0, kind=8)             &
                  + shiftl(int(b1, kind=8),  8) &
                  + shiftl(int(b2, kind=8), 16) &
                  + shiftl(int(b3, kind=8), 24)
            chunk = shiftr(chunk, iand(bit_pos, 7))
            p1 = int(iand(chunk, EER_7BIT_MASK8))
            s1 = ieor(int(iand(shiftr(chunk,  7), EER_SYMBOL_MASK8)), EER_SYMBOL_XOR)
            p2 = int(iand(shiftr(chunk, 11), EER_7BIT_MASK8))
            s2 = ieor(int(iand(shiftr(chunk, 18), EER_SYMBOL_MASK8)), EER_SYMBOL_XOR)
            ! First electron
            bit_pos = bit_pos + 7
            pos_el  = pos_el  + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 11
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = shiftl(px, EER_8K_SCALE) + shiftr(iand(s1, EER_8K_XMASK), EER_8K_XSHIFT) + 1
            y  = shiftl(py, EER_8K_SCALE) + shiftr(iand(s1, EER_8K_YMASK), EER_8K_YSHIFT) + 1
            imat(x,y,1) = imat(x,y,1) + one2
            ! Second electron
            pos_el = pos_el  + p2 + 1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 4
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = shiftl(px, EER_8K_SCALE) + shiftr(iand(s2, EER_8K_XMASK), EER_8K_XSHIFT) + 1
            y  = shiftl(py, EER_8K_SCALE) + shiftr(iand(s2, EER_8K_YMASK), EER_8K_YSHIFT) + 1
            imat(x,y,1) = imat(x,y,1) + one2
            pos_el = pos_el  + 1
        enddo
    end subroutine decode_frame_7bit_8k

    subroutine decode_frame_7bit_16k( raw_bytes, frame_start, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos, first_byte, chunk
        integer         :: p1,s1,p2,s2, bit_pos, pos_el, x, y, px, py, b0, b1, b2, b3
        pos     = frame_start
        pos_el  = 0
        bit_pos = 0
        do while( .true. )
            first_byte = pos + shiftr(bit_pos,3)
            b0 = iand(int(raw_bytes(first_byte)),   EER_BYTE_MASK)
            b1 = iand(int(raw_bytes(first_byte+1)), EER_BYTE_MASK)
            b2 = iand(int(raw_bytes(first_byte+2)), EER_BYTE_MASK)
            b3 = iand(int(raw_bytes(first_byte+3)), EER_BYTE_MASK)
            chunk = int(b0, kind=8)             &
                  + shiftl(int(b1, kind=8),  8) &
                  + shiftl(int(b2, kind=8), 16) &
                  + shiftl(int(b3, kind=8), 24)
            chunk = shiftr(chunk, iand(bit_pos, 7))
            p1 = int(iand(chunk, EER_7BIT_MASK8))
            s1 = ieor(int(iand(shiftr(chunk,  7), EER_SYMBOL_MASK8)), EER_SYMBOL_XOR)
            p2 = int(iand(shiftr(chunk, 11), EER_7BIT_MASK8))
            s2 = ieor(int(iand(shiftr(chunk, 18), EER_SYMBOL_MASK8)), EER_SYMBOL_XOR)
            ! First electron
            bit_pos = bit_pos + 7
            pos_el  = pos_el  + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 11
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = shiftl(px, EER_16K_SCALE) + iand(s1, EER_16K_XMASK) + 1
            y  = shiftl(py, EER_16K_SCALE) + shiftr(iand(s1, EER_16K_YMASK), EER_16K_YSHIFT) + 1
            imat(x,y,1) = imat(x,y,1) + one2
            ! Second electron
            pos_el = pos_el  + p2 + 1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 == EER_7BIT_SKIP ) cycle
            bit_pos = bit_pos + 4
            px = iand(pos_el, EER_XMASK)
            py = shiftr(pos_el, EER_YSHIFT)
            x  = shiftl(px, EER_16K_SCALE) + iand(s2, EER_16K_XMASK) + 1
            y  = shiftl(py, EER_16K_SCALE) + shiftr(iand(s2, EER_16K_YMASK), EER_16K_YSHIFT) + 1
            imat(x,y,1) = imat(x,y,1) + one2
            pos_el = pos_el  + 1
        enddo
    end subroutine decode_frame_7bit_16k

    subroutine decode_frame_8bit_4k( raw_bytes, frame_start, frame_end, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start, frame_end
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos
        integer         :: p1, p2, pos_el, x, y, ub1, ub2
        pos     = frame_start
        pos_el  = 0
        do while( pos < frame_end )
            ub1 = iand(int(raw_bytes(pos+1)), 255)
            ub2 = iand(int(raw_bytes(pos+2)), 255)
            p1  = iand(int(raw_bytes(pos)), 255)
            p2  = ior(shiftr(ub1, 4), shiftl(ub2, 4))
            pos_el = pos_el + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 < 255 )then
                x = iand(pos_el, 4095) + 1
                y = shiftr(pos_el, 12) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos_el = pos_el + p2
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 < 255 )then
                x = iand(pos_el, 4095) + 1
                y = shiftr(pos_el, 12) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos = pos + 3
        enddo
    end subroutine decode_frame_8bit_4k

    subroutine decode_frame_8bit_8k( raw_bytes, frame_start, frame_end, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start, frame_end
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos
        integer         :: p1,s1,p2,s2, pos_el, x, y, ub0, ub1, ub2
        pos     = frame_start
        pos_el  = 0
        do while( pos < frame_end )
            ub0 = iand(int(raw_bytes(pos)),   255)
            ub1 = iand(int(raw_bytes(pos+1)), 255)
            ub2 = iand(int(raw_bytes(pos+2)), 255)
            p1 = ub0
            s1 = ieor(iand(ub1, 15), 10)
            p2 = ior(shiftr(ub1, 4), shiftl(ub2, 4))
            s2 = ieor(shiftr(ub2, 4), 10)
            pos_el = pos_el + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 < 255 )then
                x = ior(shiftl(iand(pos_el, 4095), 1), shiftr(iand(s1, 2), 1)) + 1
                y = ior(shiftl(shiftr(pos_el, 12), 1), shiftr(iand(s1, 8), 3)) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos_el = pos_el + p2
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 < 255 )then
                x = ior(shiftl(iand(pos_el, 4095), 1), shiftr(iand(s2, 2), 1)) + 1
                y = ior(shiftl(shiftr(pos_el, 12), 1), shiftr(iand(s2, 8), 3)) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos = pos + 3
        enddo
    end subroutine decode_frame_8bit_8k

    subroutine decode_frame_8bit_16k( raw_bytes, frame_start, frame_end, imat )
        integer(kind=1), intent(in)    :: raw_bytes(0:)
        integer(kind=8), intent(in)    :: frame_start, frame_end
        integer(kind=2), intent(inout) :: imat(:,:,:)
        integer(kind=8) :: pos
        integer         :: p1,s1,p2,s2, pos_el, x, y, ub0, ub1, ub2
        pos     = frame_start
        pos_el  = 0
        do while( pos < frame_end )
            ub0 = iand(int(raw_bytes(pos)),   255)
            ub1 = iand(int(raw_bytes(pos+1)), 255)
            ub2 = iand(int(raw_bytes(pos+2)), 255)
            p1 = ub0
            s1 = ieor(iand(ub1, 15), 10)
            p2 = ior(shiftr(ub1, 4), shiftl(ub2, 4))
            s2 = ieor(shiftr(ub2, 4), 10)
            pos_el = pos_el + p1
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p1 < 255 )then
                x = ior(shiftl(iand(pos_el, 4095), 2), iand(s1, 3)) + 1
                y = ior(shiftl(shiftr(pos_el, 12), 2), shiftr(iand(s1, 12), 2)) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos_el = pos_el + p2
            if( pos_el >= EER_IMAGE_PIXELS ) exit
            if( p2 < 255 )then
                x = ior(shiftl(iand(pos_el, 4095), 2), iand(s2, 3)) + 1
                y = ior(shiftl(shiftr(pos_el, 12), 2), shiftr(iand(s2, 12), 2)) + 1
                imat(x,y,1) = imat(x,y,1) + one2
                pos_el = pos_el + 1
            endif
            pos = pos + 3
        enddo
    end subroutine decode_frame_8bit_16k

    subroutine prep_gainref( self, fname, gain )
        class(eer_decoder), intent(in)    :: self
        class(string),      intent(in)    :: fname
        class(image),       intent(inout) :: gain
        type(image) :: tmp
        integer     :: ldim_gain(3), ifoo
        logical     :: dotgain
        dotgain = (fname2format(fname) == 'J') .or. (fname2format(fname) == 'L')
        call find_ldim_nptcls(fname,ldim_gain,ifoo)
        ! gain always at desired sampling of frames
        call gain%new([self%onx,self%ony,1],self%osmpd)
        if( ldim_gain(1)==self%onx .and. ldim_gain(2)==self%ony )then
            ! gain dimensions = desired frames dimensions
            call gain%read(fname)
            if( dotgain ) call gain%flip('Y')
        else
            call tmp%new(ldim_gain, 1.)
            call tmp%read(fname)
            if( dotgain ) call tmp%flip('Y')
            call gain%zero
            if( ldim_gain(1)==EER_IMAGE_WIDTH .and. self%upsampling==2 )then
                ! gain 4K, images 8K
                call gain%upsample_gain(tmp)
            else if( ldim_gain(1)==2*EER_IMAGE_WIDTH .and. self%upsampling==1 )then
                ! gain 8K, images 4K
                call gain%downsample_gain(tmp)
            else
                THROW_HARD('Unsupported combination of eer sampling & gain reference dimensions; prep_gainref')
            endif
            call tmp%kill
        endif
        ! .mrc, taking inverse times average
        if( .not.dotgain ) call gain%inv_gain
    end subroutine prep_gainref

    integer function get_nframes( self )
        class(eer_decoder), intent(in) :: self
        get_nframes = self%nframes
    end function get_nframes

    function get_ldim( self )result( ldim )
        class(eer_decoder), intent(in) :: self
        integer :: ldim(3)
        ldim(1) = self%onx
        ldim(2) = self%ony
        ldim(3) = 1
    end function get_ldim

    real function get_smpd_out( self )
        class(eer_decoder), intent(in) :: self
        get_smpd_out = self%osmpd
    end function get_smpd_out

    real function get_smpd( self )
        class(eer_decoder), intent(in) :: self
        get_smpd = self%smpd
    end function get_smpd

    !>  Destructor
    subroutine kill( self )
        class(eer_decoder), intent(inout) :: self
        self%fhandle = c_null_ptr
        call self%fname%kill
        if( allocated(self%raw_bytes) )    deallocate(self%raw_bytes)
        if( allocated(self%frames_start) ) deallocate(self%frames_start)
        if( allocated(self%frames_sz) )    deallocate(self%frames_sz)
        self%smpd          = 0.
        self%osmpd         = 0.
        self%nx            = 0
        self%ny            = 0
        self%onx           = 0
        self%ony           = 0
        self%upsampling    = 1
        self%nframes       = 0
        self%nmax_el       = 0
        self%l_hasbeenread = .false.
        self%l_7bit        = .false.
        self%l_exists      = .false.
    end subroutine kill

end module simple_eer_factory
