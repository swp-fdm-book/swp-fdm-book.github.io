module m_psv

  use iso_fortran_env, only: real32, error_unit
  use mpi
  implicit none
  public

  integer,  parameter, public :: wp = real32
  integer,  private :: nx, nz
  real(wp), private :: dx, dz, dt
  real(wp), private :: r40x, r41x, r40z, r41z
  real(wp), private :: dtxz 
  integer,  private :: id, np, nsl
  integer,  private :: ibeg, iend
  integer,  private :: mp
  integer,  private :: id_L, id_R
  real(wp), allocatable :: sbuf_L(:), sbuf_R(:)
  real(wp), allocatable :: rbuf_L(:), rbuf_R(:)

contains

  !! --------------------------------------------------------------------- !!
  subroutine psv__initialize(nx0, nz0, dx0, dz0, dt0)

    integer,  intent(in) :: nx0, nz0
    real(wp), intent(in):: dx0, dz0, dt0 
    integer :: ierr
    !! ----

    nx = nx0
    nz = nz0 
    dx = dx0
    dz = dz0
    dt = dt0

    r40x = 9.0_wp /  8.0_wp / dx
    r41x = 1.0_wp / 24.0_wp / dx
    r40z = 9.0_wp /  8.0_wp / dz
    r41z = 1.0_wp / 24.0_wp / dz        
 
    dtxz = dt / (dx * dz)

    call mpi_comm_size(mpi_comm_world, np, ierr)  
    call mpi_comm_rank(mpi_comm_world, id, ierr)
    ibeg = id       * nx / np + 1
    iend = (id + 1) * nx / np 
    if(id == np-1) iend = nx
    id_L = id - 1
    id_R = id + 1
    if(id_L < 0   ) id_L = mpi_proc_null
    if(id_R > np-1) id_R = mpi_proc_null
  
    nsl = 2 * ((nz+2) - (-1) + 1)

    allocate(sbuf_L(2*nsl), sbuf_R(2*nsl) )
    allocate(rbuf_L(2*nsl), rbuf_R(2*nsl) )
 
    if( wp == real32 ) then
      mp = mpi_real
    else
      mp = mpi_double_precision
    end if    

  end subroutine psv__initialize

  !! --------------------------------------------------------------------- !!
  subroutine psv__array_allocation(rho, lambda, mu, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), allocatable, intent(inout) :: rho(:,:), lambda(:,:), mu(:,:)
    real(wp), allocatable, intent(inout) :: Vx(:,:), Vz(:,:)
    real(wp), allocatable, intent(inout) :: Sxx(:,:), Szz(:,:), Sxz(:,:)
    !! ----

    allocate(   rho(ibeg   :iend+1, 1:nz+1), source = 0.0_wp)
    allocate(lambda(ibeg   :iend+1, 1:nz+1), source = 0.0_wp)
    allocate(    mu(ibeg   :iend+1, 1:nz+1), source = 0.0_wp)
    allocate(    Vx(ibeg-2:iend+2 ,-1:nz+2), source = 0.0_wp)
    allocate(    Vz(ibeg-2:iend+2 ,-1:nz+2), source = 0.0_wp)
    allocate(   Sxx(ibeg-2:iend+2 ,-1:nz+2), source = 0.0_wp)
    allocate(   Szz(ibeg-2:iend+2 ,-1:nz+2), source = 0.0_wp)
    allocate(   Sxz(ibeg-2:iend+2 ,-1:nz+2), source = 0.0_wp)
   
  end subroutine psv__array_allocation

  !! --------------------------------------------------------------------- !!
  subroutine psv__set_medium(rho, lambda, mu)

    real(wp), intent(inout) :: rho(ibeg:iend+1, 1:nz+1)
    real(wp), intent(inout) :: lambda(ibeg:iend+1, 1:nz+1)
    real(wp), intent(inout) :: mu(ibeg:iend+1, 1:nz+1)
    !! --
    real(wp) :: vp, vs
    !! ----

    rho(:,:)    = 2.7
    vp          = 5.0
    vs          = vp / sqrt(3.0)               
    mu(:,:)     = rho(:,:) * vs * vs           
    lambda(:,:) = rho(:,:) * vp * vp - 2 * mu 

  end subroutine psv__set_medium

  !! --------------------------------------------------------------------- !!
  subroutine psv__chk_stability(rho, lambda, mu)

    real(wp), intent(in) :: rho(ibeg:iend+1, 1:nz+1)
    real(wp), intent(in) :: lambda(ibeg:iend+1, 1:nz+1)
    real(wp), intent(in) :: mu(ibeg:iend+1, 1:nz+1)
    !! --
    integer :: i, k
    real(wp) :: vmax, vp
    real(wp) :: dtmax
    !! ----

    vmax = 0.0
    do k=1, nz
      do i=ibeg, iend
        vp = sqrt( (lambda(i,k) + 2*mu(i,k))/rho(i,k) )
        if( vp > vmax ) vmax = vp
      end do
    end do

    dtmax = 1.0_wp &
          / ( vmax * (9.0_wp/8.0_wp + 1.0_wp/24.0_wp) &
             * sqrt( 1.0_wp/dx**2 + 1.0_wp / dz**2 ))
    
    write(*,'(a,F8.4)') 'stability condition = ', dt / dtmax
    if ( dt > dtmax ) error stop "stability condition is violated"

  end subroutine psv__chk_stability

  !! --------------------------------------------------------------------- !!
  !! 1D velocity model by Kubo et al. (2002)
  subroutine vmodel(z, vp, vs, rho)
    
    real(wp), intent(in) :: z
    real(wp), intent(out) :: vp, vs, rho

    if      ( z <   0.0 ) then; vp = 0.00; vs = 0.00; rho = 0.001
    else if ( z <   3.0 ) then; vp = 5.55; vs = 3.14; rho = 2.3
    else if ( z <  18.0 ) then; vp = 6.00; vs = 3.55; rho = 2.4
    else if ( z <  33.0 ) then; vp = 6.70; vs = 3.83; rho = 2.8
    else if ( z < 100.0 ) then; vp = 7.80; vs = 4.46; rho = 3.2
    else;                       vp = 8.40; vs = 4.57; rho = 3.3
    end if 

  end subroutine vmodel

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_vel(rho, Vx, Vz, Sxx, Szz, Sxz)
    
    real(wp), intent(in)    :: rho(ibeg:iend+1,1:nz+1)
    real(wp), intent(inout) :: Vx (ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Vz (ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(in)    :: Sxx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(in)    :: Szz(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(in)    :: Sxz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: dxSxx, dzSzz, dxSxz, dzSxz
    real(wp) :: rho_x, rho_z
    !! ----

    do k = 1, nz
      do i = ibeg, iend

        dxSxx = (Sxx(i+1,k  ) - Sxx(i  ,k  )) * r40x &
              - (Sxx(i+2,k  ) - Sxx(i-1,k  )) * r41x
        dxSxz = (Sxz(i  ,k  ) - Sxz(i-1,k  )) * r40x &
              - (Sxz(i+1,k  ) - Sxz(i-2,k  )) * r41x
        dzSzz = (Szz(i  ,k+1) - Szz(i  ,k  )) * r40z &
              - (Szz(i  ,k+2) - Szz(i  ,k-1)) * r41z
        dzSxz = (Sxz(i  ,k  ) - Sxz(i  ,k-1)) * r40z &
              - (Sxz(i  ,k+1) - Sxz(i  ,k-2)) * r41z

        rho_x = (rho(i,k) + rho(i+1,k)) / 2.0
        rho_z = (rho(i,k) + rho(i,k+1)) / 2.0

        Vx(i,k) = Vx(i,k) + (dxSxx + dzSxz) / rho_x * dt 
        Vz(i,k) = Vz(i,k) + (dxSxz + dzSzz) / rho_z * dt 
        
      end do
    end do

  end subroutine psv__update_vel

  !! --------------------------------------------------------------------- !!
  subroutine psv__update_stress(lambda, mu, Vx, Vz, Sxx, Szz, Sxz)

    real(wp), intent(in)    :: lambda(ibeg:iend+1,1:nz+1)
    real(wp), intent(in)    :: mu(ibeg:iend+1,1:nz+1)
    real(wp), intent(in)    :: Vx (ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(in)    :: Vz (ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Sxx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Szz(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Sxz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    integer :: i, k
    real(wp) :: dxVx, dzVx, dxVz, dzVz
    real(wp) :: mu_xz
    !! ----

    do k = 1, nz
      do i = ibeg, iend

        dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) * r40x &
             - (Vx(i+1,k  ) - Vx(i-2,k  )) * r41x
        dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) * r40x &
             - (Vz(i+2,k  ) - Vz(i-1,k  )) * r41x
        dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) * r40z &
             - (Vx(i  ,k+2) - Vx(i  ,k-1)) * r41z
        dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) * r40z &
             - (Vz(i  ,k+1) - Vz(i  ,k-2)) * r41z

        mu_xz = 4 * mu(i,k) * mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) / &
             ( mu(i,k)   * mu(i+1,k) * mu(i,k+1)   + &
               mu(i+1,k) * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i,k+1) * mu(i+1,k+1) + &
               mu(i,k)   * mu(i+1,k) * mu(i+1,k+1) + epsilon(1.0_wp))

        Sxx(i,k) = Sxx(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dxVx &
                 + lambda(i,k) * dzVz) * dt
        Szz(i,k) = Szz(i,k) &
                 + ((lambda(i,k) + 2 * mu(i,k)) * dzVz &
                 + lambda(i,k) * dxVx) * dt
        Sxz(i,k) = Sxz(i,k) + mu(i,k) * (dxVz + dzVx) * dt

      end do
    end do

  end subroutine psv__update_stress

  !! --------------------------------------------------------------------- !!
  subroutine psv__stress_glut(t, isrc, ksrc, tb, tr, Mxx, Mzz, Mxz, &
                              Sxx, Szz, Sxz)
    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: Mxx, Mzz, Mxz
    real(wp), intent(inout) :: Sxx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Szz(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Sxz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    real(wp) :: stf0

    stf0 = stf(t-tb, tr)

    if (ibeg-2 <= isrc .and. isrc <= iend+2) then 
      Sxx(isrc  ,ksrc  ) = Sxx(isrc  ,ksrc  ) - Mxx * stf0 * dtxz
      Szz(isrc  ,ksrc  ) = Szz(isrc  ,ksrc  ) - Mzz * stf0 * dtxz
      Sxz(isrc  ,ksrc  ) = Sxz(isrc  ,ksrc  ) - Mxz * stf0 * dtxz / 4
      Sxz(isrc  ,ksrc-1) = Sxz(isrc  ,ksrc-1) - Mxz * stf0 * dtxz / 4
    end if
    if (ibeg-2 <= isrc - 1 .and. isrc - 1 <= iend+2) then 
      Sxz(isrc-1,ksrc  ) = Sxz(isrc-1,ksrc  ) - Mxz * stf0 * dtxz / 4
      Sxz(isrc-1,ksrc-1) = Sxz(isrc-1,ksrc-1) - Mxz * stf0 * dtxz / 4
    end if

  end subroutine psv__stress_glut

  !! --------------------------------------------------------------------- !!
  subroutine psv__explosive_source(t, isrc, ksrc, tb, tr, rho, Vx, Vz)

    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: rho(ibeg:iend+1, 1:nz+1)
    real(wp), intent(inout) :: Vx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Vz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    real(wp) :: stf0
    real(wp) :: Cdt

    stf0 = stf(t-tb, tr)
    Cdt = stf0 / 2 * dt
    
    if (ibeg-2 <= isrc .and. isrc <= iend+2) then 
      Vx(isrc  ,ksrc  ) = Vx(isrc  ,ksrc  ) + Cdt / rho(isrc  ,ksrc  ) 
      Vz(isrc  ,ksrc  ) = Vz(isrc  ,ksrc  ) + Cdt / rho(isrc  ,ksrc  ) 
    end if

    if (ibeg-2 <= isrc - 1 .and. isrc - 1 <= iend+2) then 
      Vx(isrc-1,ksrc  ) = Vx(isrc-1,ksrc  ) - Cdt / rho(isrc-1,ksrc  ) 
      Vz(isrc  ,ksrc-1) = Vz(isrc  ,ksrc-1) - Cdt / rho(isrc  ,ksrc-1) 
    end if

  end subroutine psv__explosive_source
  
  !! --------------------------------------------------------------------- !!
  subroutine psv__torque_source(t, isrc, ksrc, tb, tr, rho, Vx, Vz)

    real(wp), intent(in) :: t
    integer,  intent(in) :: isrc, ksrc
    real(wp), intent(in) :: tb, tr
    real(wp), intent(in) :: rho(ibeg:iend+1, 1:nz+1)
    real(wp), intent(inout) :: Vx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Vz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    real(wp) :: stf0
    real(wp) :: Cdt

    stf0 = stf(t-tb, tr)
    Cdt = stf0 / 4 * dt
    
    if (ibeg-2 <= isrc .and. isrc <= iend+2) then 
      Vx(isrc  ,ksrc-1) = Vx(isrc  ,ksrc-1) - Cdt / rho(isrc  ,ksrc-1) 
      Vx(isrc  ,ksrc+1) = Vx(isrc  ,ksrc+1) + Cdt / rho(isrc  ,ksrc+1) 
    end if

    if (ibeg-2 <= isrc - 1 .and. isrc - 1 <= iend+2) then 
      Vx(isrc-1,ksrc-1) = Vx(isrc-1,ksrc-1) - Cdt / rho(isrc-1,ksrc-1) 
      Vx(isrc-1,ksrc+1) = Vx(isrc-1,ksrc+1) + Cdt / rho(isrc-1,ksrc+1) 
      Vz(isrc-1,ksrc  ) = Vz(isrc-1,ksrc  ) + Cdt / rho(isrc-1,ksrc  ) 
      Vz(isrc-1,ksrc-1) = Vz(isrc-1,ksrc-1) + Cdt / rho(isrc-1,ksrc-1)      
    end if

    if (ibeg-2 <= isrc + 1 .and. isrc + 1 <= iend+2) then 
      Vz(isrc+1,ksrc  ) = Vz(isrc+1,ksrc  ) - Cdt / rho(isrc+1,ksrc  ) 
      Vz(isrc+1,ksrc-1) = Vz(isrc+1,ksrc-1) - Cdt / rho(isrc+1,ksrc-1) 
    end if

  end subroutine psv__torque_source

  !! --------------------------------------------------------------------- !!  
  function stf(t, tr)

    real(wp)             :: stf
    real(wp), intent(in) :: t
    real(wp), intent(in) :: tr
    !! --
    real(wp), parameter  :: pi = atan(1.0_wp) * 4
    !! ----

    if(0 <= t .and. t <= tr) then 
        stf = 3 * pi / (4 * tr) * sin(pi * t / tr)**3
    else 
        stf = 0.0_wp
    end if

  end function stf    

  !! --------------------------------------------------------------------- !!
  subroutine psv__snapshot(n, Vx, Vz)

    integer,  intent(in) :: n
    real(wp), intent(in) :: Vx(ibeg-2:iend+2,-1:nz+2)
    real(wp), intent(in) :: Vz(ibeg-2:iend+2,-1:nz+2)
    !! --
    integer :: io
    real(wp) :: dxVx, dxVz, dzVx, dzVz
    real(wp) :: div, rot
    character(80) :: fn_out
    integer :: i, k
    !! ----

    write(fn_out,'(A,I4.4,A,I2.2,A)') 'psv.', n, '.', id, '.out'
    open(newunit=io, file=fn_out, action='write', status='unknown')

    do k=1, nz
      do i=ibeg, iend
        dxVx = (Vx(i  ,k  ) - Vx(i-1,k  )) / dx
        dxVz = (Vz(i+1,k  ) - Vz(i  ,k  )) / dx
        dzVx = (Vx(i  ,k+1) - Vx(i  ,k  )) / dz
        dzVz = (Vz(i  ,k  ) - Vz(i  ,k-1)) / dz      
        div = dxVx + dzVz
        rot = dzVx - dxVz
        write(io,'(2F9.3,4ES12.3E3)') &
             (i-1)*dx, (k-1)*dz, Vx(i,k), Vz(i,k), div, rot
      end do
      write(io,*) 
    end do
    close(io)

  end subroutine psv__snapshot

  !! --------------------------------------------------------------------- !!
  subroutine psv__comm_stress(Sxx, Sxz)

    real(wp), intent(inout) :: Sxx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Sxz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    integer :: ireq(4), ierr
    integer :: istat(mpi_status_size, 4)
    !! ----

    sbuf_L(    1:  nsl) = reshape(Sxx(ibeg:ibeg+1,-1:nz+2), (/nsl/))
    sbuf_L(nsl+1:2*nsl) = reshape(Sxz(ibeg:ibeg+1,-1:nz+2), (/nsl/))
    sbuf_R(    1:  nsl) = reshape(Sxx(iend-1:iend,-1:nz+2), (/nsl/))
    sbuf_R(nsl+1:2*nsl) = reshape(Sxz(iend-1:iend,-1:nz+2), (/nsl/))

    call mpi_isend(sbuf_L, 2*nsl, mp, id_L, 1, mpi_comm_world, ireq(1), ierr)
    call mpi_isend(sbuf_R, 2*nsl, mp, id_R, 2, mpi_comm_world, ireq(2), ierr)
    call mpi_irecv(rbuf_L, 2*nsl, mp, id_L, 2, mpi_comm_world, ireq(3), ierr)
    call mpi_irecv(rbuf_R, 2*nsl, mp, id_R, 1, mpi_comm_world, ireq(4), ierr)

    call mpi_waitall(4, ireq, istat, ierr)

    Sxx(ibeg-2:ibeg-1, -1:nz+2) = reshape(rbuf_L(    1:  nsl), (/2, nsl/2/))
    Sxz(ibeg-2:ibeg-1, -1:nz+2) = reshape(rbuf_L(nsl+1:2*nsl), (/2, nsl/2/))
    Sxx(iend+1:iend+2, -1:nz+2) = reshape(rbuf_R(    1:  nsl), (/2, nsl/2/))
    Sxz(iend+1:iend+2, -1:nz+2) = reshape(rbuf_R(nsl+1:2*nsl), (/2, nsl/2/))
    
  end subroutine psv__comm_stress

  !! --------------------------------------------------------------------- !!
  subroutine psv__comm_vel(Vx, Vz)

    real(wp), intent(inout) :: Vx(ibeg-2:iend+2 ,-1:nz+2)
    real(wp), intent(inout) :: Vz(ibeg-2:iend+2 ,-1:nz+2)
    !! --
    integer :: ireq(4), ierr
    integer :: istat(mpi_status_size, 4)
    !! ----

    sbuf_L(    1:  nsl) = reshape(Vx(ibeg:ibeg+1,-1:nz+2), (/nsl/))
    sbuf_L(nsl+1:2*nsl) = reshape(Vz(ibeg:ibeg+1,-1:nz+2), (/nsl/))
    sbuf_R(    1:  nsl) = reshape(Vx(iend-1:iend,-1:nz+2), (/nsl/))
    sbuf_R(nsl+1:2*nsl) = reshape(Vz(iend-1:iend,-1:nz+2), (/nsl/))

    call mpi_isend( sbuf_L, 2*nsl, mp, id_L, 1, mpi_comm_world, ireq(1), ierr)
    call mpi_isend( sbuf_R, 2*nsl, mp, id_R, 2, mpi_comm_world, ireq(2), ierr)
    call mpi_irecv( rbuf_L, 2*nsl, mp, id_L, 2, mpi_comm_world, ireq(3), ierr)
    call mpi_irecv( rbuf_R, 2*nsl, mp, id_R, 1, mpi_comm_world, ireq(4), ierr)

    call mpi_waitall(4, ireq, istat, ierr)

    Vx(ibeg-2:ibeg-1, -1:nz+2) = reshape(rbuf_L(    1:  nsl), (/2, nsl/2/))
    Vz(ibeg-2:ibeg-1, -1:nz+2) = reshape(rbuf_L(nsl+1:2*nsl), (/2, nsl/2/))
    Vx(iend+1:iend+2, -1:nz+2) = reshape(rbuf_R(    1:  nsl), (/2, nsl/2/))
    Vz(iend+1:iend+2, -1:nz+2) = reshape(rbuf_R(nsl+1:2*nsl), (/2, nsl/2/))

  end subroutine psv__comm_vel

end module m_psv