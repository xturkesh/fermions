module free_fermions
use, intrinsic :: iso_fortran_env, dp=> real64
use helper

implicit none 

type fermions
    integer :: sites, num 
    complex(dp), allocatable, dimension(:,:) :: umat, cmat, umat0
    complex(dp), allocatable, dimension(:,:) :: hmat, exph
    complex(dp), allocatable, dimension(:) :: hj, jj 
    complex(dp), allocatable, dimension(:,:) :: evecs
    real(dp), allocatable, dimension(:) :: evals
    logical :: bc 
contains 
    procedure :: init 
    procedure :: init_state
    procedure :: build_ham 
    procedure :: exp_ham 
    procedure :: diag_ham 
    procedure :: exp_ham_diag 
    procedure :: hayden_preskill 
    procedure :: normalize 
    procedure :: entropy 
    procedure :: negativity 
    procedure :: correlation 
    procedure :: dest  
end type fermions


contains 

subroutine init(state,lsys,num,bc)
class(fermions) :: state 
integer :: lsys, num 
logical, optional :: bc 
if (present(bc)) then 
    state%bc = bc 
else 
    state%bc = .false.
end if 
state%sites = lsys 
state%num = num 
if (allocated(state%cmat)) deallocate(state%cmat)
allocate(state%cmat(1:lsys,1:lsys))
if (allocated(state%umat)) deallocate(state%umat)
allocate(state%umat(1:lsys,1:num))
if (allocated(state%umat0)) deallocate(state%umat0)
allocate(state%umat0(1:lsys,1:num))
if (allocated(state%hmat)) deallocate(state%hmat)
allocate(state%hmat(1:lsys,1:lsys))
if (allocated(state%exph)) deallocate(state%exph)
allocate(state%exph(1:lsys,1:lsys))
if (allocated(state%jj)) deallocate(state%jj)
allocate(state%jj(1:lsys))
if (allocated(state%hj)) deallocate(state%hj)
allocate(state%hj(1:lsys))
if (allocated(state%evecs)) deallocate(state%evecs)
allocate(state%evecs(1:lsys,1:lsys))
if (allocated(state%evals)) deallocate(state%evals)
allocate(state%evals(1:lsys))
end subroutine 

subroutine dest(state)
class(fermions) :: state
if (allocated(state%cmat)) deallocate(state%cmat)
if (allocated(state%umat)) deallocate(state%umat)
if (allocated(state%umat0)) deallocate(state%umat0)
if (allocated(state%hmat)) deallocate(state%hmat)
if (allocated(state%exph)) deallocate(state%exph)
if (allocated(state%jj)) deallocate(state%jj)
if (allocated(state%hj)) deallocate(state%hj)
if (allocated(state%evecs)) deallocate(state%evecs)
if (allocated(state%evals)) deallocate(state%evals)
end subroutine 

subroutine build_ham(state,jcoup,hmag)
class(fermions) :: state
real(dp), dimension(:) :: jcoup, hmag
integer :: i
associate(ls=> state%sites, hmat => state%hmat, jj=>state%jj, hj=> state%hj)
hmat = zero
do i =1,ls
    jj(i) = jcoup(i)
    hj(i) = hmag(i)
    hmat(i,i) = -ii*hmag(i)
end do
! bonds (i,i+1): the loop must stop at ls-1, hmat(ls,ls+1) is out of bounds
do i =1,ls-1
    hmat(i,i+1) = -ii*jcoup(i)
    hmat(i+1,i) = -ii*jcoup(i)
end do
if (state%bc) then
    hmat(ls,1) = -ii*jcoup(ls)
    hmat(1,ls) = -ii*jcoup(ls)
end if
end associate
end subroutine 

subroutine init_state(state)
class(fermions) :: state
integer :: i 
associate(ls => state%sites, ns=> state%num, u => state%umat0)
u = zero
do i=1,ns
    if (mod(i,2)==0) then
        u(2*i,i) = one
    end if
end do
end associate
end subroutine 

subroutine exp_ham(state,  t)
class(fermions) :: state 
real(dp) :: t
associate(hmat=>state%hmat,exph=>state%exph,uin=>state%umat0,uout=>state%umat)
call expm(t,hmat,exph)
uout = matmul(exph,uin)
end associate
end subroutine 

subroutine diag_ham(state)
! eigen-decomposition of the single-particle Hamiltonian H = i*hmat (hmat = -i H)
class(fermions) :: state
associate(ls=>state%sites,hmat=>state%hmat,evecs=>state%evecs,evals=>state%evals)
evecs = ii*hmat
call eigh(ls,evecs,evals)
end associate
end subroutine 

subroutine exp_ham_diag(state, t)
! same as exp_ham, but exp(-i H t) is built from the eigen-decomposition of diag_ham:
! stable for arbitrarily long times (no scaling and squaring)
class(fermions) :: state
real(dp) :: t
integer :: k
complex(dp), allocatable, dimension(:,:) :: tmp
associate(ls=>state%sites,exph=>state%exph,evecs=>state%evecs,evals=>state%evals, &
          uin=>state%umat0,uout=>state%umat)
allocate(tmp(ls,ls))
do k=1,ls
    tmp(:,k) = evecs(:,k)*exp(-ii*evals(k)*t)
end do
exph = matmul(tmp,conjg(transpose(evecs)))
uout = matmul(exph,uin)
deallocate(tmp)
end associate
end subroutine 

subroutine hayden_preskill(state,la,ld,dec,mi)
! Hayden-Preskill recovery through the Gaussian unitary exph = exp(-i H t).
! Alice = sites 1..la, Bob's region D = last ld sites, C = sites 1..ls-ld.
! With s_k the singular values of the block exph(C,A):
!   dec = prod_k (1+s_k^2)^2 - 1            (Renyi-2 decoding error, dA*dC*tr[rho_{A'C}^2]-1)
!   mi  = 2 sum_k [ln 2 - H2((1+s_k)/2)]    (von Neumann mutual information I(A':C))
class(fermions) :: state
integer :: la, ld, lc, k
real(dp) :: dec, mi, x, p
real(dp), allocatable, dimension(:) :: sv
complex(dp), allocatable, dimension(:,:) :: blk
lc = state%sites - ld
allocate(blk(lc,la),sv(min(lc,la)))
blk = state%exph(1:lc,1:la)
call svdvals(lc,la,blk,sv)
dec = 1._dp
mi = 0._dp
do k=1,min(lc,la)
    x = min(sv(k),1._dp)
    dec = dec*(1._dp+x*x)**2
    p = 0.5_dp*(1._dp+x)
    mi = mi + 2._dp*log(2._dp)
    if (p>0._dp) mi = mi + 2._dp*p*log(p)
    if (p<1._dp) mi = mi + 2._dp*(1._dp-p)*log(1._dp-p)
end do
dec = dec - 1._dp
deallocate(blk,sv)
end subroutine 

subroutine normalize(state)
class(fermions) :: state
associate(ls=>state%sites,num=>state%num,u=>state%umat)
call qr(ls,num,u)
end associate
end subroutine 

subroutine correlation(state) 
class(fermions) :: state 
associate(u => state%umat, corr => state%cmat)
corr = matmul(u,conjg(transpose(u)))
end associate
end subroutine

subroutine entropy(state,a1,a2,ent)
class(fermions) :: state 
real(dp) :: ent, ee  
integer :: a1, a2, la, i 
real(dp), allocatable, dimension(:) :: eigs
complex(dp), allocatable, dimension(:,:) :: wmat 
la = a2-a1+1 
allocate(eigs(la),wmat(la,la))
call state%correlation 
wmat = state%cmat(a1:a2,a1:a2)
call eigvalsh(la,wmat,eigs)
ent = 0._dp 
do i=1,la 
    ee = eigs(i)
    if (ee>0._dp .and. ee<1._dp) then 
        ent = ent - (1._dp - ee)*log(1._dp-ee) - ee*log(ee)
    end if
end do
deallocate(eigs,wmat)
end subroutine 

subroutine negativity(state)
class(fermions) :: state

end subroutine negativity


end module free_fermions