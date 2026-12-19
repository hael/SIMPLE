!@descr: TCP client that sends a request and reads the reply from the first reachable server of a list
! connect() reuses a healthy socket, else tries each comma-separated IP with SO_KEEPALIVE and
! TCP_TIMEOUT_MS connect/send/receive timeouts. send_recv_msg does a single send and a single read (no
! partial-send or fragment reassembly) and reconnects up to TCP_MAX_RETRIES times on failure.
module simple_ipc_tcp_socket_client
use, intrinsic :: iso_c_binding,   only: c_int, c_char, c_size_t, c_loc, c_null_char
use simple_posix,                  only: c_socket, c_connect, c_send, c_close, c_read, c_usleep
use simple_core_module_api,        only: logfhandle, string
use simple_ipc_tcp_socket_helpers, only: c_pollfd, fd_is_healthy, TCP_MAX_MSG

implicit none

integer, parameter, public  :: TCP_MAX_RETRIES = 5
integer, parameter, public  :: TCP_TIMEOUT_MS  = 1000    ! 1 second timeout for connect/send/recv operations
logical, parameter, private :: DEBUG           = .false. ! Debug flag

public :: ipc_tcp_socket_client
public :: c_pollfd

private
#include "simple_local_flags.inc"

type :: ipc_tcp_socket_client
    private
    integer             :: port = -1
    integer(kind=c_int) :: fd   = -1
    type(string)        :: server_ips
    type(string)        :: server_ip
    integer             :: retry_backoff_ms = TCP_TIMEOUT_MS ! pause between send_recv_msg retries
  contains
    procedure :: new
    procedure :: connect
    procedure :: kill
    procedure :: send_recv_msg
    procedure :: set_retry_backoff_ms
end type ipc_tcp_socket_client

contains

    ! Reset state and set the target server list and port.
    subroutine new(self, server_list, port)
        class(ipc_tcp_socket_client), intent(inout) :: self
        type(string),                 intent(in)    :: server_list
        integer,                      intent(in)    :: port
        call self%kill() ! close any existing connection and reset state
        self%port       = port
        self%server_ips = server_list
    end subroutine new

    ! Pause between the retries of send_recv_msg (default TCP_TIMEOUT_MS); 0 retries at once.
    ! Tests of the failure path set it to 0 so that five retries do not cost four seconds.
    subroutine set_retry_backoff_ms(self, backoff_ms)
        class(ipc_tcp_socket_client), intent(inout) :: self
        integer,                      intent(in)    :: backoff_ms
        self%retry_backoff_ms = max(0, backoff_ms)
    end subroutine set_retry_backoff_ms

    ! Close an open socket (if any) and reset object fields.
    subroutine kill(self)
        class(ipc_tcp_socket_client), intent(inout) :: self
        integer(kind=c_int) :: rc
        if( self%fd >= 0 ) then
            rc = c_close(self%fd)
            if( rc /= 0 ) write(logfhandle,'(A,I0)') '>>> IPC_TCP_SOCKET_CLIENT: c_close failed in kill(), rc=', rc
        end if
        self%fd         = -1
        self%port       = -1
        self%server_ip  = string('')
        self%server_ips = string('')
    end subroutine kill

    ! Try each IP in self%server_ips on self%port until one connects.
    ! Reuses self%fd if it is still healthy.  SO_KEEPALIVE keeps dead connections from hanging send/recv calls indefinitely, but
    ! per-socket send/receive timeouts are always set on new connections.
    ! self%fd remains -1 if every IP is unreachable.
    subroutine connect( self )
        class(ipc_tcp_socket_client), intent(inout) :: self
        integer(kind=c_int) :: fd, rc
        character(len=513)  :: iplist
        character(len=64)   :: token
        integer             :: i, tok_start, iplen, tok_len, tlen
        if( self%port < 0 )                        return
        if( .not. self%server_ips%is_allocated() ) return
        ! reuse the existing connection if it is still open and healthy
        if( self%fd >= 0 ) then
            if( fd_is_healthy(self%fd) ) then
                if( DEBUG ) write(logfhandle,'(A,A,A,I0)') '>>> IPC_TCP_SOCKET_CLIENT: reusing healthy existing connection to server: ', &
                    self%server_ip%to_char(), ' on port ', self%port
                return
            end if
            if( DEBUG ) write(logfhandle,'(A)') '>>> IPC_TCP_SOCKET_CLIENT: existing connection is not healthy, closing and retrying'
            rc = c_close(self%fd)
            self%fd = -1
        end if
        self%server_ip = string('')
        iplist    = trim(self%server_ips%to_char()) // ","
        iplen     = len_trim(iplist)
        tok_start = 1
        do i = 1, iplen
            if( iplist(i:i) == ',' ) then
                tok_len = i - tok_start
                if( tok_len > 0 ) then
                    token = adjustl(iplist(tok_start : tok_start + tok_len - 1))
                    tlen  = len_trim(token)
                    if( tlen > 0 .and. tlen <= 64 ) then
                        fd = c_socket()
                        if( fd >= 0 ) then
                            rc = c_connect(fd, token(1:tlen)//c_null_char, self%port, TCP_TIMEOUT_MS)
                            if( rc == 0 ) then
                                self%fd = fd
                                self%server_ip = string(token(1:tlen))
                                if( DEBUG ) write(logfhandle,'(A,A,A,I0)')'>>> IPC_TCP_SOCKET connected to server: ', &
                                    self%server_ip%to_char(), ' on port ', self%port
                                return
                            end if
                            rc = c_close(fd)
                            if( rc /= 0 ) write(logfhandle,'(A,I0)') '>>> IPC_TCP_SOCKET_CLIENT: c_close failed after failed connect, rc=', rc
                        end if
                    end if
                end if
                tok_start = i + 1
            end if
        end do
        write(logfhandle,'(A,I0)') '>>> IPC_TCP_SOCKET_CLIENT: failed to connect to any server IP on port ', self%port
    end subroutine connect

    ! Reconnect after an error or EOF. A reply contains at least one byte.
    subroutine send_recv_msg( self, snd_buffer, rcv_buffer, sent, nread )
        class(ipc_tcp_socket_client),                intent(inout) :: self
        character(kind=c_char), target,              intent(inout) :: rcv_buffer(TCP_MAX_MSG)
        character(len=:),       allocatable, target, intent(in)    :: snd_buffer
        logical,                                     intent(out)   :: sent
        integer,                                     intent(out)   :: nread
        integer(kind=c_int)    :: rc
        integer(kind=c_size_t) :: nr
        integer                :: itry
        sent  = .false.
        nread = 0
        do itry = 1, TCP_MAX_RETRIES
            call self%connect() ! ensure we have a connection before trying to send
            if( self%fd >= 0 ) then
                rc = int(c_send(self%fd, c_loc(snd_buffer), int(len(snd_buffer), c_size_t)))
                if( rc >= 0 ) then
                    nr = c_read(self%fd, c_loc(rcv_buffer), int(size(rcv_buffer), c_size_t))
                    if( nr > 0_c_size_t ) then
                        sent  = .true.
                        nread = int(nr)
                        return
                    end if
                end if
                ! send or recv failed — discard the broken socket so connect() reconnects
                rc = c_close(self%fd)
                self%fd = -1
            end if
            if( itry < TCP_MAX_RETRIES .and. self%retry_backoff_ms > 0 )then
                rc = c_usleep(self%retry_backoff_ms * 1000_c_int)
            endif
        end do
        write(logfhandle,'(A)') '>>> IPC_TCP_SOCKET_CLIENT: send_recv_msg failed after retries'
    end subroutine send_recv_msg

end module simple_ipc_tcp_socket_client
