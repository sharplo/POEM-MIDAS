
  MODULE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER, PARAMETER :: FILE_NAME_LEN_MAX = 80
  
  INTEGER, PARAMETER :: IF_PGF_INIT   = 10, & 
                        IF_PGF_APPROX = 11, &
                        IF_PGF_EXACT  = 12, &  
                        IF_PGF_ERROR  = 13, &
                        IF_PGF_NORMS  = 14, & 
                        IF_PGF_SLOPES = 15, &
                        IF_PGF_ORDER  = 16, &  
                        IF_USER_INPUT = 99
  
  INTEGER, PARAMETER :: ADVEC_EQ      = 1, & 
                        ADVEC_DIFF_EQ = 2

  INTEGER, PARAMETER :: ADVEC_EQ_LOW        = 10, &
                        ADVEC_EQ_UPP        = 49, &  
                        ADVEC_DIFF_EQ_LOW   = 50, & 
                        ADVEC_DIFF_EQ_UPP   = 99
  
  INTEGER, PARAMETER :: ADVEC_EQ_LW        = 10, &
                        ADVEC_EQ_WB        = 11, & 
                        ADVEC_EQ_RK2_U2    = 12, &
                        ADVEC_EQ_RK4_C2    = 13, & 
                        ADVEC_EQ_BTCS      = 20, &   
                        ADVEC_DIFF_EQ_FTBS = 50, & 
                        ADVEC_DIFF_EQ_FTCS = 51
                        
  INTEGER, PARAMETER :: OVS_TYPE_MES = 1, & 
                        OVS_TYPE_MMS = 2
                        
  INTEGER, PARAMETER :: ES_TYPE_COMPUTE  = 1, & 
                        ES_TYPE_ESTIMATE = 2                                            
                        
  INTEGER, PARAMETER :: CRAZY_VALUE_INT = -987654321

  DOUBLE PRECISION :: pi 
    
  END MODULE ModGlobal