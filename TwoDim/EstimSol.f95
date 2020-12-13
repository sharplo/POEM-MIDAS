MODULE Estimated_Exact_Solution

	USE Data_Structure
	USE Matrix_Inverse

CONTAINS

	SUBROUTINE POEM(igl, phi_es, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:,:), coef(:,:,:)

		INTEGER :: nx, ny, ef, r1, r2, jj1, jj2, kk1, kk2, i, j, k
		REAL, ALLOCATABLE :: e21(:,:,:), matR(:,:), invR(:,:)
		REAL :: rp

		nx = gl(igl)%sl(1)%nx
		ny = gl(igl)%sl(1)%ny

		ALLOCATE(phi_es(nx,ny), coef(nc,nx,ny), e21(nc,nx,ny), matR(nc,nc), invR(nc,nc), &
			STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate phi_es, coef, e21, matR, invR !"
			STOP
		END IF

		DO i = 1, nc

			! Select spatially collcated grid points
			SELECT CASE(refine)
			CASE("t")
				r1 = 1.
				r2 = 1.
			CASE("c")
				r1 = 2**(i-1)
				r2 = 2**(i)
			CASE DEFAULT
				WRITE(*,*) "Error: Not written yet !"
				STOP
			END SELECT

			! Compute estimated error
			DO k = 1, ny
				kk1 = (k-1) * r1 + 1
				kk2 = (k-1) * r2 + 1
				DO j = 1, nx
					jj1 = (j-1) * r1 + 1
					jj2 = (j-1) * r2 + 1
					e21(i,j,k) = gl(igl+i  )%sl(1)%appSol(jj2,kk2) &
						         - gl(igl+i-1)%sl(1)%appSol(jj1,kk1)
				END DO
			END DO

		END DO

		! Construct matrix of refinement ratios
		DO j = 1, nc
			jj1 = (j-1)*3
			rp = rt**(po(jj1+1)) * rx**(po(jj1+2)) * ry**(po(jj1+3))
			DO i = 1, nc
				matR(i,j) = rp**(i-1) * (rp - 1.)
			END DO
		END DO

		! Invert matrix
		invR(:,:) = MatrixInverse(matR)

		! Compute coefficient terms
		DO k = 1, ny
			coef(:,:,k) = MATMUL(invR, e21(:,:,k))
		END DO

		! Compute estimated exact solution
		DO k = 1, ny
			DO j = 1, nx
				phi_es(j,k) = gl(igl)%sl(1)%appSol(j,k)
				DO i = 1, nc
					phi_es(j,k) = phi_es(j,k) - coef(i,j,k)
				END DO
			END DO
		END DO

		DEALLOCATE(e21, matR, invR, STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot deallocate e21, matR, invR !"
			STOP
		END IF

	END SUBROUTINE POEM

END MODULE Estimated_Exact_Solution
