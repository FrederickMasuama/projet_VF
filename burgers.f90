PROGRAM burgers

  USE iso_fortran_env
  
  IMPLICIT NONE


  INTEGER, PARAMETER :: r8 = REAL64
  REAL(r8), PARAMETER :: pi = ACOS(-1.)
  
  REAL(r8), DIMENSION(:), ALLOCATABLE :: u0, un, flux, x, u, uexact
  REAL(r8) ::dt, dx, date, Tfinal, xmin, xmax, CFL
  INTEGER :: Nx, i, methode

  !parametres

  xmin = -5.0_r8
  xmax = 5.0_r8
  Nx = 500
  dx = (xmax - xmin)/REAL(Nx, r8)
  Tfinal = 1_r8
  methode = 2
 
  CFL = 0.8_r8

  !allocation
  ALLOCATE(x(1:Nx+1), u0(1:Nx+1), un(1:Nx+1), flux(1:Nx), u(1:Nx+1), uexact(1:Nx+1))

  call initialiser(u0,x)
  u = u0

  call solveur(u, methode)

  ! Calcul de la solution exacte au temps final
!!$  DO i = 1, Nx+1
!!$     uexact(i) = solution_exacte(date, x(i))
!!$  END DO

  ! Ecriture des deux solutions
  call ecrire_solution(x, u, uexact)


  
CONTAINS

  !========================================================================
  
  SUBROUTINE initialiser(u0,x)

    IMPLICIT NONE

    REAL(r8), INTENT(OUT) ::  x(1:Nx+1), u0(1:Nx+1)

    !$OMP SIMD
    DO i = 1, Nx+1
       x(i) = xmin + (REAL(i, r8) - 1.0_r8) * dx
       u0(i) = cond_init_1(x(i))
    END DO

!!$
!!$    !$OMP SIMD
!!$    DO i = 1, Nx+1
!!$
!!$       x(i) = xmin + (REAL(i, r8) - 1) * dx
!!$
!!$       IF (x(i) < 0.5_r8) THEN
!!$          u0(i) = 2.0_r8
!!$       ELSE
!!$          u0(i) = 1.0_r8
!!$       END IF
!!$
!!$    END DO
    
    END SUBROUTINE initialiser
    
    !=====================================================================

    !condition initiale
    
   FUNCTION cond_init_1(x) RESULT(val)

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: x
    REAL(r8) :: val

    IF (x < 0.5_r8) THEN
       val = 2.0_r8
    ELSE
       val = 1.0_r8
    END IF

  END FUNCTION cond_init_1

  !-----------------------------------------------------------------------
  
  FUNCTION cond_init_2(x) RESULT(val) ! condition initiale
    implicit none

    REAL(r8), INTENT(IN) :: x
    REAL(r8)             :: val
  
    val = sin(2_r8 * pi * x)     
    
  END FUNCTION cond_init_2
  
  !=====================================================================
FUNCTION flux_physique(u) RESULT(f)

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: u
    REAL(r8) :: f

    f = 0.5_r8 * u * u

  END FUNCTION flux_physique

  !-----------------------------------------------------------------------
!!$   FUNCTION flux_physique(u) RESULT(val)
!!$    implicit none
!!$
!!$    REAL(r8), INTENT(IN) :: u
!!$    REAL(r8)             :: val
!!$  
!!$    val = u*(u*u - 1.0_r8)     
!!$    
!!$  END FUNCTION flux_physique

  !====================================================================
  FUNCTION df(u) RESULT(sol) !dérivé du flux_physique 

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: u
    REAL(r8) :: sol

    sol = u

END FUNCTION df
  !=====================================================================
SUBROUTINE solveur(u, methode)

    IMPLICIT NONE

    REAL(r8), INTENT(INOUT) :: u(1:Nx+1)
    INTEGER, INTENT(IN) :: methode
    INTEGER :: niter
    REAL(r8)  :: aux
    

    date = 0.0_r8
    niter = 0

    aux = 0.0_r8

    !$OMP SIMD REDUCTION(MAX:aux)
    
!!$    calcul_aux : DO i = 1, Nx
!!$       IF (aux <= ABS(df(u(i)))) THEN
!!$          aux = ABS(df(u(i)))
!!$          END IF
!!$       END DO calcul_aux


   

   
    calcul_aux : DO i = 1, Nx !la vitesse max

       aux = MAX(aux, ABS(df(u(i))))

    END DO calcul_aux
    
    Boucle_en_temps: DO WHILE (date < Tfinal)

       dt = MIN(CFL * dx/ABS(aux), Tfinal - date)

       ! Calcul des flux selon la methode choisie
       CALL calculer_flux(Nx, u, flux, dt, dx, methode)

       ! Avancement d'un pas de temps
       !$OMP SIMD
       avancement_de_un_pas: DO i = 2, Nx

          un(i) = u(i) - dt/dx * (flux(i) - flux(i-1))

       END DO avancement_de_un_pas

       ! Conditions aux limites
       un(1) = un(2)
       un(Nx+1) = un(Nx)

       ! Mise a jour
       u = un

       date = date + dt
       niter = niter + 1

    END DO Boucle_en_temps

    PRINT *, "Nombre d'iterations :", niter
    PRINT *, "Temps final :", date

END SUBROUTINE solveur
  
  !======================================================================
SUBROUTINE calculer_flux(Nx, u, flux, dt, dx, methode)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: Nx, methode

    REAL(r8), INTENT(IN) :: u(1:Nx+1)
    REAL(r8), INTENT(IN) :: dt, dx

    REAL(r8), INTENT(OUT) :: flux(1:Nx)

    INTEGER :: i

    DO i = 1, Nx

       SELECT CASE(methode)

       CASE(1)

          ! Flux de Godunov 
          flux(i) = flux_godunov(u(i), u(i+1))

      CASE(2)
         
         flux(i) = flux_lax_friedrichs(u(i), u(i+1), dx, dt)

      CASE(3)

         flux(i) = flux_lax_wendroff(u(i), u(i+1), a, dx, dt)

      CASE(4)

         flux(i) = flux_hll(u(i),u(i+1))

       CASE DEFAULT

          PRINT *, "Erreur : methode inconnue"
          STOP

       END SELECT

    END DO

END SUBROUTINE calculer_flux
  
  !======================================================================
 SUBROUTINE ecrire_solution(x, u, uexact)

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: x(1:Nx+1)
    REAL(r8), INTENT(IN) :: u(1:Nx+1)
    REAL(r8), INTENT(IN) :: uexact(1:Nx+1)
    INTEGER :: i

    OPEN(unit=20, file="solution.dat", status="replace", &
         action="write")

    !$OMP SIMD
    DO i = 1, Nx+1
       WRITE(20,*) x(i), u(i), uexact(i)
    END DO

    CLOSE(20)

  END SUBROUTINE ecrire_solution
  
  !========================================================================
  FUNCTION flux_godunov(ul,ur) RESULT(f)

    IMPLICIT NONE
    REAL(r8), INTENT(IN) :: ul, ur
    REAL(r8) :: f, sigma, epsilon

    epsilon = 0.1e-12

    IF((ul - ur) < epsilon) THEN !cas d'égalité 
       f = flux_physique(ul)
    END IF
    
    IF (ul < ur) THEN  !cas détente
       if(df(ul) > 0) then
          f = flux_physique(ul)
       else if (df(ur) < 0) then
          f = flux_physique(ur)
       else
          f = 0
       end if
    END IF
    
    IF(ul > ur) THEN !cas de choc
       sigma = 0.5_r8 * (ur + ul)

       if (sigma >= 0) then
          f = flux_physique(ul)
       else
          f = flux_physique(ur)
       end if
       
    END IF

    END FUNCTION flux_godunoV 
   
  !=======================================================================
FUNCTION flux_lax_friedrichs(ul, ur, dx, dt) RESULT(f)

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: ul, ur, dx, dt
    REAL(r8) :: f

    f = 0.5_r8 * (flux_physique(ul) + flux_physique(ur)) &
        - 0.5_r8 * dx/dt * (ur - ul)

END FUNCTION flux_lax_friedrichs

  !=====================================================================
!!$FUNCTION flux_lax_wendroff(ul, ur, a, dx, dt) RESULT(f)
!!$
!!$    IMPLICIT NONE
!!$
!!$    REAL(r8), INTENT(IN) :: ul, ur, a, dx, dt
!!$    REAL(r8) :: f
!!$
!!$    f = 0.5_r8 * a * (ul + ur) &
!!$        - 0.5_r8 * a**2 * dt/dx * (ur - ul)
!!$
!!$  END FUNCTION flux_lax_wendroff

SUBROUTINE flux_lax_wendroff(Nx, u, flux, dt, dx)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: Nx

    REAL(r8), INTENT(IN) :: u(1:Nx+1)
    REAL(r8), INTENT(IN) :: dt, dx

    REAL(r8), INTENT(OUT) :: flux(1:Nx)

    REAL(r8) :: fg, fd, a
    INTEGER :: i

    DO i = 1, Nx

        fg = flux_physique(u(i))
        fd = flux_physique(u(i+1))

        IF (ABS(u(i+1)-u(i)) > 1.0E-12_r8) THEN
            a = (fd-fg)/(u(i+1)-u(i))
        ELSE
            a = 0.0_r8
        END IF

        flux(i) = 0.5_r8*(fg+fd) &
                - 0.5_r8*(dt/dx)*a*(fd-fg)

    END DO

END SUBROUTINE flux_lax_wendroff

  !======================================================================
  FUNCTION flux_hll(ul,ur) RESULT(f)

    IMPLICIT NONE

    REAL(r8), INTENT(IN) :: ul, ur
    REAL(r8) :: f, lambda ! lambdal, lambdar

    lambda = MAX(ABS(df(ul)),ABS(df(ur)))
    f = 5.0_r8 * (flux_physique(ul) + flux_physique(ur)) - 0.5_r8 * lambda * (ur - ul)

    END FUNCTION flux_hll

  !======================================================================
!!$  FUNCTION solution_exacte() RESULT(val)
!!$
!!$       Da riscrivere ! 
!!$END FUNCTION solution_exacte
    !======================================================================

!!$    SUBROUTINE muscl()
!!$      END SUBROUTINE muscl
    !=====================================================================
end program burgers

