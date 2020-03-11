
  MODULE ModData
    
  IMPLICIT NONE
        
  TYPE t_levels  
    INTEGER :: nt,nx
    DOUBLE PRECISION :: cfl,dino,dt,dx,l1,l2,l8,t
    DOUBLE PRECISION, DIMENSION(:), POINTER :: e,p,rhs,rhsSum,u,ue,un,x
    DOUBLE PRECISION, DIMENSION(:), POINTER :: a,b,c,d
  END TYPE t_levels  
    
  TYPE(t_levels), DIMENSION(:), POINTER :: levels  
    
  END MODULE ModData