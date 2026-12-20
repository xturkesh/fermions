program main_hp
! Hayden-Preskill recovery in the random-hopping chain (open boundaries).
! usage: driver_hp lsys la ld delta outfile [ndis] [jfile]
!   Alice = first la sites, Bob = last ld sites, J_i = u_i**delta.
!   If jfile is given the lsys-1 couplings are read from it (one per line) and ndis = 1.
! output columns: realization, time, decoding error delta, I(A:C)
use, intrinsic :: iso_fortran_env, dp=> real64
use free_fermions
use helper
implicit none 

integer :: lsys, la, ld, nt, ti, ndis, ri, i, nargs
real(dp) :: eps, delta, tmax, tmin, tt, dec, mi
real(dp), allocatable, dimension(:) :: trange, jhop, hmag  
character(200) :: arg, fname, jfile
logical :: fromfile
type(fermions) :: state

nargs = command_argument_count()
call get_command_argument(1,arg); read(arg,*) lsys
call get_command_argument(2,arg); read(arg,*) la
call get_command_argument(3,arg); read(arg,*) ld
call get_command_argument(4,arg); read(arg,*) delta
call get_command_argument(5,fname)
ndis = 100
if (nargs>=6) then
    call get_command_argument(6,arg); read(arg,*) ndis
end if
fromfile = (nargs>=7)

call init_random_seed

nt = 60
tmax = 1e12_dp
tmin = 1e-1_dp
eps = exp((log(tmax)-log(tmin))/real(nt-1,dp))

allocate(trange(nt),jhop(lsys),hmag(lsys))
do ti=1,nt 
    trange(ti) = tmin*(eps**real(ti-1,dp))
end do 
hmag = 0._dp 
jhop = 0._dp

if (fromfile) then
    call get_command_argument(7,jfile)
    open(unit=77,file=jfile,action='read')
    do i=1,lsys-1
        read(77,*) jhop(i)
    end do
    close(77)
    ndis = 1
end if

open(unit=88,file=fname,action='write',position='append')
call state%init(lsys,lsys/2,.false.)
do ri = 1,ndis 
    if (.not. fromfile) then
        call random_number(jhop)
        jhop = jhop**delta 
    end if
    call state%build_ham(jhop,hmag)
    call state%init_state()
    call state%diag_ham()
    do ti = 1,nt 
        tt = trange(ti)
        call state%exp_ham_diag(tt)
        call state%hayden_preskill(la,ld,dec,mi)
        write(88,'(I6,ES26.15,2ES26.15)') ri, tt, dec, mi
    end do 
end do
call state%dest
close(88)

deallocate(trange,jhop,hmag)
end program
