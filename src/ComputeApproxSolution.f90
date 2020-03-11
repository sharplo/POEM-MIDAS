
  SUBROUTINE ComputeApproxSolution(il)

  USE ModData
  USE ModGlobal
  USE ModInterfaces
  USE ModMatrixTD
  USE ModMS
  USE ModUserInput
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  LOGICAL :: convFlag
  INTEGER :: it,ix,nt,nx
  DOUBLE PRECISION :: a,cfl,dino,dt,dx,nu,term
  DOUBLE PRECISION, DIMENSION(:), POINTER :: av,bv,cv,dv,rhs,rhsSum,u,un,x
    
    
  nt = levels(il)%nt  
  nx = levels(il)%nx  
  
  dt = levels(il)%dt
  dx = levels(il)%dx
  
  cfl  = levels(il)%cfl
  dino = levels(il)%dino
  
  a  = cfl*dx/dt
  nu = dino*dx**2/dt

  x   => levels(il)%x  
  u   => levels(il)%u
  un  => levels(il)%un
  
  rhs    => levels(il)%rhs
  rhsSum => levels(il)%rhsSum
  
  av => levels(il)%a
  bv => levels(il)%b
  cv => levels(il)%c
  dv => levels(il)%d
     
! ******************************************************************************  
! Steady problem
! ******************************************************************************  

  IF ( (ovsType == OVS_TYPE_MMS) .AND. & 
       (FloatEqual(oMS,0.0D0) .EQV. .TRUE.) ) THEN
    convFlag = .FALSE.
  
    WRITE(*,*) 'Running steady simulation...'
  
    SELECT CASE ( im )
      CASE ( ADVEC_EQ_WB )
        timeLoop_advec_eq_wb: DO it = 1,ntmax
          un(1) = u(1) & 
                - 0.5D0*cfl*   (3.0D0*u(1) - 4.0D0*u(nx) + u(nx-1)) & 
                + 0.5D0*cfl**2*(      u(1) - 2.0D0*u(nx) + u(nx-1)) & 
                + dt*GetSourceMS(x(1),levels(il)%t,dt,a,nu) 

          term = ABS(un(1) - u(1))

          un(2) = u(2) & 
                - 0.5D0*cfl*   (3.0D0*u(2) - 4.0D0*u(1) + u(nx)) & 
                + 0.5D0*cfl**2*(      u(2) - 2.0D0*u(1) + u(nx)) & 
                + dt*GetSourceMS(x(2),levels(il)%t,dt,a,nu) 

          term = term + ABS(un(2) - u(2))

          DO ix = 3,nx
            un(ix) = u(ix) & 
                   - 0.5D0*cfl*   (3.0D0*u(ix) - 4.0D0*u(ix-1) + u(ix-2)) & 
                   + 0.5D0*cfl**2*(      u(ix) - 2.0D0*u(ix-1) + u(ix-2)) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 

            term = term + ABS(un(ix) - u(ix))
          END DO ! ix
                    
          IF ( term/(DBLE(nx)*dt) < tol ) THEN
            convFlag = .TRUE. 
            EXIT timeLoop_advec_eq_wb
          ELSE 
            u(:) = un(:)
          END IF ! term
        END DO timeLoop_advec_eq_wb
        
        IF ( convFlag .EQV. .TRUE. ) THEN 
          WRITE(*,*) 'Converged in',it,'steps!' 
        ELSE 
          WRITE(*,*) 'Not converged!',term/(DBLE(nx)*dt)
        END IF ! convFlag
      CASE DEFAULT 
        WRITE(*,*) 'ERROR - Not coded yet!'
        STOP
    END SELECT ! im 
  
! ******************************************************************************  
! Unsteady problem
! ******************************************************************************  
  
  ELSE 
    WRITE(*,*) 'Running unsteady simulation...'  
  
    levels(il)%t = 0.0D0
  
! ==============================================================================  
!   Select method
! ==============================================================================  
  
    SELECT CASE ( im )
    
! ------------------------------------------------------------------------------    
!     Advection equation: Lax-Wendroff method
! ------------------------------------------------------------------------------    
    
      CASE ( ADVEC_EQ_LW )
        DO it = 1,nt
          un(1) = u(1) & 
                - 0.5D0*cfl   *(u(2)              - u(nx)) & 
                + 0.5D0*cfl**2*(u(2) - 2.0D0*u(1) + u(nx)) & 
                + dt*GetSourceMS(x(1),levels(il)%t,dt,a,nu) 

          DO ix = 2,nx-1
            un(ix) = u(ix) & 
                   - 0.5D0*cfl   *(u(ix+1)               - u(ix-1)) & 
                   + 0.5D0*cfl**2*(u(ix+1) - 2.0D0*u(ix) + u(ix-1)) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix

          un(nx) = u(nx) & 
                 - 0.5D0*cfl   *(u(1)               - u(nx-1)) & 
                 + 0.5D0*cfl**2*(u(1) - 2.0D0*u(nx) + u(nx-1)) & 
                 + dt*GetSourceMS(x(nx),levels(il)%t,dt,a,nu) 
    
          u(:) = un(:)
          levels(il)%t = it*dt
        END DO ! it 
        
! ------------------------------------------------------------------------------    
!     Advection equation: Warming-Beam method
! ------------------------------------------------------------------------------    
    
      CASE ( ADVEC_EQ_WB )
        DO it = 1,nt
          un(1) = u(1) & 
                - 0.5D0*cfl*   (3.0D0*u(1) - 4.0D0*u(nx) + u(nx-1)) & 
                + 0.5D0*cfl**2*(      u(1) - 2.0D0*u(nx) + u(nx-1)) & 
                + dt*GetSourceMS(x(1),levels(il)%t,dt,a,nu) 

          un(2) = u(2) & 
                - 0.5D0*cfl*   (3.0D0*u(2) - 4.0D0*u(1) + u(nx)) & 
                + 0.5D0*cfl**2*(      u(2) - 2.0D0*u(1) + u(nx)) & 
                + dt*GetSourceMS(x(2),levels(il)%t,dt,a,nu) 

          DO ix = 3,nx
            un(ix) = u(ix) & 
                   - 0.5D0*cfl*   (3.0D0*u(ix) - 4.0D0*u(ix-1) + u(ix-2)) & 
                   + 0.5D0*cfl**2*(      u(ix) - 2.0D0*u(ix-1) + u(ix-2)) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix
  
          u(:) = un(:)
          levels(il)%t = it*dt
        END DO ! it         
        
! ------------------------------------------------------------------------------    
!     Advection equation: RK2 with U2
! ------------------------------------------------------------------------------    
    
      CASE ( ADVEC_EQ_RK2_U2 )
        DO it = 1,nt
        
! ------- Stage 1 --------------------------------------------------------------
  
          CALL ComputeRHS(im,nx,dx,a,u,rhs)

          DO ix = 1,nx
            un(ix) = u(ix) & 
                   + 0.5D0*dt*rhs(ix) & 
                   + 0.5D0*dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix

! ------- Stage 2 --------------------------------------------------------------

          levels(il)%t = (it-0.5D0)*dt

          CALL ComputeRHS(im,nx,dx,a,un,rhs)

          DO ix = 1,nx
            un(ix) = u(ix) & 
                   + dt*rhs(ix) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix          

! ------- Update solution and time --------------------------------------------
  
          u(:) = un(:)
          levels(il)%t = it*dt
        END DO ! it          
        
! ------------------------------------------------------------------------------    
!     Advection equation: RK4 with C2
! ------------------------------------------------------------------------------    
    
      CASE ( ADVEC_EQ_RK4_C2 )
        DO it = 1,nt

! ------- Stage 1 --------------------------------------------------------------

          CALL ComputeRHS(im,nx,dx,a,u,rhs)

          DO ix = 1,nx
            rhs(ix)    = rhs(ix) + GetSourceMS(x(ix),levels(il)%t,dt,a,nu)
            rhsSum(ix) = rhs(ix)
          
            un(ix) = u(ix) + 0.5D0*dt*rhs(ix)
          END DO ! ix

! ------- Stage 2 --------------------------------------------------------------

          levels(il)%t = (it-0.5D0)*dt

          CALL ComputeRHS(im,nx,dx,a,un,rhs)

          DO ix = 1,nx
            rhs(ix)    = rhs(ix)    + GetSourceMS(x(ix),levels(il)%t,dt,a,nu)
            rhsSum(ix) = rhsSum(ix) + 2.0D0*rhs(ix)

            un(ix) = u(ix) + 0.5D0*dt*rhs(ix)
          END DO ! ix          

! ------- Stage 3 --------------------------------------------------------------

          CALL ComputeRHS(im,nx,dx,a,un,rhs)

          DO ix = 1,nx
            rhs(ix)    = rhs(ix)    + GetSourceMS(x(ix),levels(il)%t,dt,a,nu)
            rhsSum(ix) = rhsSum(ix) + 2.0D0*rhs(ix)

            un(ix) = u(ix) + dt*rhs(ix)
          END DO ! ix          

! ------- Stage 4 --------------------------------------------------------------

          levels(il)%t = it*dt

          CALL ComputeRHS(im,nx,dx,a,un,rhs)

          DO ix = 1,nx
            rhs(ix)    = rhs(ix)    + GetSourceMS(x(ix),levels(il)%t,dt,a,nu)
            rhsSum(ix) = rhsSum(ix) + rhs(ix)

            un(ix) = u(ix) + dt*rhsSum(ix)/6.0D0
          END DO ! ix          

! ------- Update solution ------------------------------------------------------
  
          u(:) = un(:)
        END DO ! it                               

! ------------------------------------------------------------------------------    
!     Advection equation: BE and C2
! ------------------------------------------------------------------------------    

      CASE ( ADVEC_EQ_BTCS )
        DO it = 1,nt
          levels(il)%t = it*dt ! Done here to get right time for source term

          av(:) = -0.5D0*cfl
          bv(:) =  1.0D0
          cv(:) =  0.5D0*cfl
  
          DO ix = 1,nx
            dv(ix) = u(ix) + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix
  
          CALL InvertMatrixTDP(nx,av,bv,cv,dv,un)
          
          u(:) = un(:)          
        END DO ! it                       

! ------------------------------------------------------------------------------    
!     Advection-diffusion equation: FTBS method
! ------------------------------------------------------------------------------    

      CASE ( ADVEC_DIFF_EQ_FTBS )
        DO it = 1,nt
          un(1) = u(1) & 
                - cfl* (             u(1) - u(nx)) & 
                + dino*(u(2) - 2.0D0*u(1) + u(nx)) & 
                + dt*GetSourceMS(x(1),levels(il)%t,dt,a,nu) 

          DO ix = 2,nx-1
            un(ix) = u(ix) & 
                   - cfl* (                u(ix) - u(ix-1)) & 
                   + dino*(u(ix+1) - 2.0D0*u(ix) + u(ix-1)) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix

          un(nx) = u(nx) & 
                 - cfl* (             u(nx) - u(nx-1)) & 
                 + dino*(u(1) - 2.0D0*u(nx) + u(nx-1)) & 
                 + dt*GetSourceMS(x(nx),levels(il)%t,dt,a,nu) 
  
          u(:) = un(:)
          levels(il)%t = it*dt
        END DO ! it 

! ------------------------------------------------------------------------------    
!     Advection-diffusion equation: FTCS method
! ------------------------------------------------------------------------------    

      CASE ( ADVEC_DIFF_EQ_FTCS )
        DO it = 1,nt
          un(1) = u(1) & 
                - 0.5D0*cfl*(u(2)              - u(nx)) & 
                + dino*     (u(2) - 2.0D0*u(1) + u(nx)) & 
                + dt*GetSourceMS(x(1),levels(il)%t,dt,a,nu) 

          DO ix = 2,nx-1
            un(ix) = u(ix) & 
                   - 0.5D0*cfl*(u(ix+1)               - u(ix-1)) & 
                   + dino*     (u(ix+1) - 2.0D0*u(ix) + u(ix-1)) & 
                   + dt*GetSourceMS(x(ix),levels(il)%t,dt,a,nu) 
          END DO ! ix

          un(nx) = u(nx) & 
                 - 0.5D0*cfl*(u(1)               - u(nx-1)) & 
                 + dino*     (u(1) - 2.0D0*u(nx) + u(nx-1)) & 
                 + dt*GetSourceMS(x(nx),levels(il)%t,dt,a,nu) 
  
          u(:) = un(:)
          levels(il)%t = it*dt
        END DO ! it 

! ------------------------------------------------------------------------------    
!     Default
! ------------------------------------------------------------------------------    

      CASE DEFAULT
        WRITE(*,*) 'ERROR - Reached default!'
        STOP
    END SELECT ! im
  END IF ! oMS

! ******************************************************************************  
! 
! ******************************************************************************  

  END SUBROUTINE ComputeApproxSolution
