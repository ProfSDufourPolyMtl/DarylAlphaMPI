      module BlasAddonsMod
!       USE IFPORT ! POUR ICC !!!!!!!!
!       use HSL_ZD11_double, Only : ZD11_type

      double precision, parameter, private  :: LIMIT = epsilon(1.0d0)
      contains
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DNRMINF(n,x)
      implicit none 

! ARGUMENT(S)
      integer, intent(in)                       :: n
      double precision, dimension(:), intent(in):: x

! VARIABLE(S)
      integer                                   :: i            = 0
      double precision                          :: absxi        = 0.0d0

! VERIFICATION(S)
      if( n < 1)then 
          DNRMINF = 0.0d0
          return
      endif 

! CALCUL DE LA NORME INFINIE VERSION (PAS RAPIDE)
      DNRMINF = ABS(x(1))
      if(N == 1) return

      do i = 2, n
         absxi = ABS(x(i))

         if(DNRMINF < absxi)then 
            DNRMINF = absxi
         endif
      enddo 

      return
      end function DNRMINF
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DFRONORM(N, T)
      implicit none
! ARGUMENT(S)
      integer, intent(in)                             :: N
      double precision, dimension(:,:), intent(in)    :: T

! VARIABLES
      integer                                   :: i
      integer                                   :: j

! VERIFICATION 
      if(N < 1) then 
         DFRONORM = 0.0d0
         return
      endif

      if(N == 1) then
         DFRONORM = ABS(T(1,1))
         return
      endif

! CALCUL DE LA NORME DE FROBENIUS D'UN TENSEUR
      DFRONORM = 0.0d0

      do j = 1, N
         do i = 1, N
            DFRONORM = DFRONORM + T(i,j)*T(i,j)
         enddo
      enddo

      DFRONORM = DSQRT(2.0d0*DFRONORM)

      return
      end function DFRONORM
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DZEROS(n, tbl)
      implicit none 
! ARGUMENTS 
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(inout)   :: tbl

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: m            = 0

! VERIFICATION DE POSITIVITE
      if(n <= 0) return 

      m = mod(N,7)
      if(m /= 0) then
         do i = 1,m 
            tbl(i) = 0.0d0
         enddo
      endif 

      if(n < 7) return

      m=m+1
      do i=m,n,7
         tbl(i)   = 0.0d0
         tbl(i+1) = 0.0d0
         tbl(i+2) = 0.0d0
         tbl(i+3) = 0.0d0
         tbl(i+4) = 0.0d0
         tbl(i+5) = 0.0d0
         tbl(i+6) = 0.0d0
      enddo

      return
      end subroutine DZEROS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine IZEROS(n, tbl)
      implicit none 
! ARGUMENTS 
      integer, intent(in)                       :: n ! taille de tbl
      integer, dimension(:), intent(inout)      :: tbl
! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: m            = 0

! VERIFICATION DE POSITIVITE
      if(n <= 0) return

      m = mod(N,7)
      if(m /= 0) then
         do i = 1,m 
            tbl(i) = 0
         enddo
      endif 

      if(n < 7) return

      m=m+1
      do i=m,n,7
         tbl(i)   = 0
         tbl(i+1) = 0
         tbl(i+2) = 0
         tbl(i+3) = 0
         tbl(i+4) = 0
         tbl(i+5) = 0
         tbl(i+6) = 0
      enddo

      return
      end subroutine IZEROS
!======================================================================!
!                                                                      !
!======================================================================!
!C Trouve sur le site suivant:
!C    http://www.netlib.org/slatec/lin
!*DECK ICOPY
      SUBROUTINE ICOPY (N, IX, INCX, IY, INCY)
      implicit none
!C***BEGIN PROLOGUE  ICOPY
!C***PURPOSE  Copy a vector.
!C***LIBRARY   SLATEC (BLAS)
!C***CATEGORY  D1A5
!C***TYPE      INTEGER (ICOPY-S, DCOPY-D, CCOPY-C, ICOPY-I)
!C***KEYWORDS  BLAS, COPY, LINEAR ALGEBRA, VECTOR
!C***AUTHOR  Boland, W. Robert, (LANL)
!C           Clemens, Reginald, (PLK)
!C***MODIF   Rivard, Roland
!    Ajout des "!", du "implicit none" et des declarations necessaires.
!C***DESCRIPTION
!C
!C                B L A S  Subprogram
!C    Description of Parameters
!C
!C     --Input--
!C        N  number of elements in input vector(s)
!C       IX  integer vector with N elements
!C     INCX  storage spacing between elements of IX
!C       IY  integer vector with N elements
!C     INCY  storage spacing between elements of IY
!C
!C     --Output--
!C       IY  copy of vector IX (unchanged if N <= 0)
!C
!C     Copy integer IX to integer IY.
!C     For I = 0 to N-1, copy  IX(LX+I*INCX) to IY(LY+I*INCY),
!C     where LX = 1 if INCX .GE. 0, else LX = 1+(1-N)*INCX, and LY is
!C     defined in a similar way using INCY.
!C
!C***REFERENCES  C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!C                 Krogh, Basic linear algebra subprograms for Fortran
!C                 usage, Algorithm No. 539, Transactions on
!C                 Mathematical
!C                 Software 5, 3 (September 1979), pp. 308-323.
!C***ROUTINES CALLED  (NONE)
!C***REVISION HISTORY  (YYMMDD)
!C   930201  DATE WRITTEN
!C***END PROLOGUE  ICOPY
      INTEGER IX(*), IY(*), N, INCX, INCY, IIX, IIY, M, MP1, NS, I
!C***FIRST EXECUTABLE STATEMENT  ICOPY
      IF (N <= 0) RETURN
      IF (INCX == INCY) IF (INCX-1) 5,20,60
!C
!C     Code for unequal or nonpositive increments.
!C
    5 IIX = 1
      IIY = 1
      IF (INCX < 0) IIX = (-N+1)*INCX + 1
      IF (INCY < 0) IIY = (-N+1)*INCY + 1
      DO 10 I = 1,N
        IY(IIY) = IX(IIX)
        IIX = IIX + INCX
        IIY = IIY + INCY
   10 CONTINUE
      RETURN
!C
!C     Code for both increments equal to 1.
!C
!C     Clean-up loop so remaining vector length is a multiple of 7.
!C
   20 M = MOD(N,7)
      IF (M == 0) GO TO 40
      DO 30 I = 1,M
        IY(I) = IX(I)
   30 CONTINUE
      IF (N < 7) RETURN
   40 MP1 = M + 1
      DO 50 I = MP1,N,7
        IY(I) = IX(I)
        IY(I+1) = IX(I+1)
        IY(I+2) = IX(I+2)
        IY(I+3) = IX(I+3)
        IY(I+4) = IX(I+4)
        IY(I+5) = IX(I+5)
        IY(I+6) = IX(I+6)
   50 CONTINUE
      RETURN
!C
!C     Code for equal, positive, non-unit increments.
!C
   60 NS = N*INCX
      DO 70 I = 1,NS,INCX
        IY(I) = IX(I)
   70 CONTINUE
      RETURN
      END SUBROUTINE ICOPY
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DAPERMXPY(N,A,PERM,X,Y)
      implicit none 
! ARGUMENT 
      integer, intent(in)                             :: N
      double precision, intent(in)                    :: A
      integer, dimension(:), intent(in)               :: PERM
      double precision, dimension(:), intent(inout)   :: X
      double precision, dimension(:), intent(inout)   :: Y

! VARIABLES
      integer                                   :: i 
      integer                                   :: K

! VERIFICATION 
      if(A == 0.0d0) return

! CORPS DE LA FONCTION
      do i = 1, N
         K = PERM(i)
         Y(i) = Y(i) + A*X(K)
      enddo

      return
      end subroutine DAPERMXPY
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DXDIVY(N,X,Y)
      implicit none 
! ARGUMENT 
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(inout)   :: X
      double precision, dimension(:), intent(inout)   :: Y

! VARIABLES
      integer                                   :: i 
      integer                                   :: m
      
! ASSERTION : Y(i) /= 0 pour tout i 

! CORPS DE LA FONCTION
!       do i = 1, N
!          X(i) = X(i)/Y(i)
!       enddo
      
 ! VERIFICATION DE POSITIVITE
      if(N <= 0) return

      m = mod(N,4)
      if(m /= 0) then
         do i = 1,m 
            X(i) = X(i)/Y(i)
         enddo
      endif 

      if(n < 4) return

      m=m+1
      do i=m,n,4
         X(i)   = X(i)  /Y(i)
         X(i+1) = X(i+1)/Y(i+1) 
         X(i+2) = X(i+2)/Y(i+2) 
         X(i+3) = X(i+3)/Y(i+3)
      enddo     

      return
      end subroutine DXDIVY      
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine iqsort(tbl, left, right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: tbl
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp        

! LE TRI RAPIDE
      if( left < right)then
         i = left
         j = right
         pivot = tbl((i+j)/2)

         do while (i <= j)
            do while (tbl(i) < pivot) 
               i = i+1
            enddo

            do while (tbl(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j)then
! DES LIGNES
               itmp    = tbl(i)
               tbl(i) = tbl(j)
               tbl(j) = itmp

               i = i+1
               j = j-1
            endif
         enddo
         call iqsort(tbl, left, j)
         call iqsort(tbl, i, right)
      endif
      end subroutine iqsort 
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine dqsort(tbl, left, right)
      implicit none  
! ARGUMENTS
      double precision, dimension(:)            :: Tbl
      integer                                   :: left, right

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      double precision                          :: pivot        = 0.0d0
      double precision                          :: dtmp         = 0.0d0

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = tbl((i+j)/2)

         do while (i <= j)
            do while (tbl(i) < pivot) 
               i = i+1
            enddo

            do while (tbl(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! DES LIGNES
               dtmp   = tbl(i)
               tbl(i) = tbl(j)
               tbl(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call dqsort(tbl, left, j)
         call dqsort(tbl, i, right)
      endif
      end subroutine dqsort
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine dqsort2(tbl, val, left, right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: tbl
      double precision, dimension(:)             :: val
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp        

      double precision                           :: dtmp        

! LE TRI RAPIDE
      if( left < right)then
         i = left
         j = right
         pivot = tbl((i+j)/2)

         do while (i <= j)
            do while (tbl(i) < pivot) 
               i = i+1
            enddo

            do while (tbl(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j)then
! DES LIGNES
               itmp   = tbl(i)
               tbl(i) = tbl(j)
               tbl(j) = itmp

! DES VALEURS
               dtmp   = val(i)
               val(i) = val(j)
               val(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call dqsort2(tbl, val, left, j)
         call dqsort2(tbl, val, i, right)
      endif
      end subroutine dqsort2    
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine iqsort2(tbl, val, left, right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: tbl
      integer, dimension(:)                      :: val
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp        

      integer                                    :: itmp2        

! LE TRI RAPIDE
      if( left < right)then
         i = left
         j = right
         pivot = tbl((i+j)/2)

         do while (i <= j)
            do while (tbl(i) < pivot) 
               i = i+1
            enddo

            do while (tbl(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j)then
! DES LIGNES
               itmp    = tbl(i)
               tbl(i) = tbl(j)
               tbl(j) = itmp

! DES VALEURS
               itmp2   = val(i)
               val(i) = val(j)
               val(j) = itmp2

               i = i+1
               j = j-1
            endif
         enddo
         call iqsort2(tbl, val, left, j)
         call iqsort2(tbl, val, i, right)
      endif
      end subroutine iqsort2      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConvexCombination(N,RV)
      implicit none 
! ARGUMENTS
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(out)  :: RV 

! CONSTRUCTION D'UNE COMBINAISON CONVEXE SUIVANT UN LOI UNIFORME SUR 
! UN SIPLEX.
      call INIT_RANDOM_SEED()
      call RANDOM_NUMBER(RV(2:N))
      call DQSORT(RV,2,N)
      RV(1)     = 0.0d0
      RV(1:N-1) = RV(2:N) - RV(1:N-1)
      RV(N)     = 1.0d0 - RV(N) 

      end subroutine ConvexCombination
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCG(D, M, x, b, tol, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(in)    :: M
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(in)      :: b
      double precision, intent(in)                    :: tol
      integer, intent(out)                            :: err 

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rpw         =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: pMp         = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: nrminfx     = 0.0d0
     
      integer                                   :: k           = 0

! rpw
! r  p  w 
! 1  2  3

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION(S)
      if(D < 1)then 
         err = 1 
         return 
      endif

      if(D == 1)then 
         if(ABS(M(1,1)) > LIMIT)then
            x(1) = b(1)/M(1,1)
            err = 0 
         else
            err = 2
         endif

         return
      endif 

! ALLOCATION(S)
      allocate(rpw(D,3), stat = err)
      if(err /= 0) return

! INITIALISATION
      nrminfx = DNRMINF(D,x)
! r = b
      call DCOPY(D, b, 1, rpw(:,1), 1)

      if(nrminfx /= 0.0d0) then
! r = b - M*x
         call dgemv('N', D, D, -1.0d0, M, D, x, 1, 1.0d0, rpw(:,1), 1)
      endif

! p = r
      call DCOPY(D, rpw(:,1), 1, rpw(:,2), 1)

! rho1 = <r,r>
      rho0  = DDOT(D, rpw(:,1), 1, rpw(:,1), 1)

! ON FORCE UNE ITERATION
      nrm2r = DSQRT(rho0) + tol

      k = 0
! BOUCLE PRINCIPALE
      do while(k < 2*D .and. nrm2r > tol)
         k = k + 1

! w = A*p
         call dgemv('N',D,D,1.0d0,M,D,rpw(:,2),1,0.0d0,rpw(:,3),1)

! alpha = rho0/pMp
         pMp = DDOT(D, rpw(:,2), 1, rpw(:,3), 1)

         if(abs(pMp) <= LIMIT)then 
            err = 3 
            return
         endif

         alpha = rho0/pMp

! x = x + alpha*p
         call DAXPY(D, alpha, rpw(:,2), 1, x(1:D), 1)

! r = r - alpha*w
         call DAXPY(D, -alpha, rpw(:,3), 1, rpw(:,1), 1)

         rho1  = DDOT(D, rpw(:,1), 1, rpw(:,1), 1)
         beta  = rho1/rho0
         rho0  = rho1

! p = r + beta*p
         call DSCAL(D, beta, rpw(:,2), 1)
         call DAXPY(D, 1.0d0, rpw(:,1), 1, rpw(:,2), 1)

         nrm2r = DSQRT(rho0)
      enddo

      if(nrm2r > tol) then 
         err = 4
      else
         err = 0
      endif

! DESALLOCATION
      deallocate(rpw)
      nullify(rpw)

      return 
      end subroutine DCG
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCGS(D, M, x, b, tol, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(in)    :: M
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(in)      :: b
      double precision, intent(in)                    :: tol
      integer, intent(out)                            :: err 

! VARIABLE(S)
      double precision, dimension(:,:), pointer  :: uprrhvqt    =>NULL()
      double precision                           :: rho0        = 0.0d0
      double precision                           :: rho1        = 0.0d0
      double precision                           :: alpha       = 0.0d0
      double precision                           :: sigma       = 0.0d0
      double precision                           :: beta        = 0.0d0
      double precision                           :: nrm2r       = 0.0d0
      double precision                           :: nrminfx     = 0.0d0

      integer                                    :: k           = 0

! uprrhv
! u  p  r  rh v  q  t  tmp
! 1  2  3  4  5  6  7  8

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION 
      if(D < 1)then 
         err = 1 
         return 
      endif

      if(D == 1)then 
         if(ABS(M(1,1)) > LIMIT)then
            x(1) = b(1)/M(1,1)
            err = 0
         else
            err = 2
         endif

         return
      endif 

! ALLOCATION(S)
      allocate(uprrhvqt(D,7), stat = err)
      if(err /= 0) return

! INITIALISATION
      nrminfx = DNRMINF(D,x(1:D))
! r = b
      call DCOPY(D, b(1:D), 1, uprrhvqt(:,3), 1)

      if(nrminfx /= 0.0d0) then
! r = b - M*x
         call dgemv
     &   (
     &   'N', D, D, -1.0d0, M, D, x, 1, 1.0d0, uprrhvqt(:,3), 1
     &   )
      endif

! u  = r
      call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)

! p  = r
      call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,2), 1)

! rh  = r
      call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,4), 1)

! APPLICATION DU PRECONDITIONNEUR A DROITE
! v  = M*r
      call dgemv
     &   (
     &   'N', D, D, 1.0d0, M, D, uprrhvqt(:,3), 1, 0.0d0, 
     &   uprrhvqt(:,5), 1
     &   )

! rho0 = <rh,r>
      rho0  = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
      k     = 0

      nrm2r = DNRM2(D, uprrhvqt(:,3), 1)

! ON FORCE UNE ITERATION
      nrm2r = nrm2r + tol

! BOUCLE PRINCIPALE
      do while(k < 2*D .and. nrm2r > tol)
         k = k + 1
! sigma = <rh,v>
         sigma = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,5), 1)

         if(ABS(rho0)  <= LIMIT  .or. ABS(sigma) <= LIMIT) then
            err = 3
            return
         endif 

         alpha = rho0/sigma

! q = u - alpha*v
         call DCOPY(D, uprrhvqt(:,1), 1, uprrhvqt(:,6), 1)
         call DAXPY(D, -alpha, uprrhvqt(:,5), 1, uprrhvqt(:,6),1)

! t = u + q
         call DCOPY(D, uprrhvqt(:,1), 1, uprrhvqt(:,7), 1)
         call DAXPY(D, 1.0d0, uprrhvqt(:,6), 1, uprrhvqt(:,7), 1)

! x = x + alpha*t
         call DAXPY(D, alpha, uprrhvqt(:,7), 1, x(1:D),1)

! u = R*t
         call dgemv
     &   (
     &   'N', D, D, 1.0d0, M, D, uprrhvqt(:,7), 1, 0.0d0, 
     &   uprrhvqt(:,1), 1
     &   )

!r = r - alpha*u 
         call DAXPY(D,-alpha, uprrhvqt(:,1), 1, uprrhvqt(:,3), 1)

! rho1 = <rh,r>
         rho1  = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
         beta = rho1/rho0
         rho0 = rho1

! u = r + beta*q
         call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)
         call DAXPY(D, beta, uprrhvqt(:,6), 1, uprrhvqt(:,1), 1)

! p = u + beta*q + beta**2.0d0*p
         call DSCAL(D, beta*beta, uprrhvqt(:,2), 1)
         call DAXPY(D, beta, uprrhvqt(:,6), 1, uprrhvqt(:,2), 1)
         call DAXPY(D, 1.0d0, uprrhvqt(:,1), 1, uprrhvqt(:,2), 1)

! v = M*p
         call dgemv
     &   (
     &   'N', D, D, 1.0d0, M, D, uprrhvqt(:,2), 1, 0.0d0, 
     &   uprrhvqt(:,5), 1
     &   )

         nrm2r = DNRM2(D, uprrhvqt(:,3), 1)
      enddo

      if(nrm2r > tol) then 
         err = 4
      else
         err = 0
      endif

! DESALLOCATION 
      deallocate(uprrhvqt)
      nullify(uprrhvqt)

      return
      end subroutine DCGS
!======================================================================!
!                                                                      !
!======================================================================!
! A UTILISER AVEC MODERATION
      subroutine DCGSINV(D, M, tol, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(inout) :: M
      double precision, intent(in)                    :: tol
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: k 
      double precision, dimension(:,:), pointer :: invM        =>NULL()
      double precision, dimension(:,:), pointer :: uprrhvqt    =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: sigma       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0



! uprrhv
! u  p  r  rh v  q  t  tmp
! 1  2  3  4  5  6  7  8

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! VERIFICATION 
      if(D < 1)then 
         err = 1 
         return 
      endif

      if(D == 1)then 
         if(ABS(M(1,1)) > LIMIT)then
            M(1,1) = 1.0d0/M(1,1)
            err = 0
         else
            err = 1
         endif

         return
      endif 

! ALLOCATION(S)
      allocate(uprrhvqt(D,7), stat = err)
      if(err /= 0) return

      allocate(invM(D,D), stat = err)
      if(err /= 0) return

! CALCUL DE L'INVERSE APPROXIMATIF
      STOPTOL = tol/DSQRT(1.0d0*D)
      do i = 1, D
! INITIALISATION
         call DZEROS(D, invM(:,i))

! r = ei
         call DZEROS(D, uprrhvqt(:,3))
         uprrhvqt(i,3) = 1.0d0

! u  = r
         call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)

! p  = r
         call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,2), 1)

! rh  = r
         call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,4), 1)

! v  = M*r
         call dgemv
     &   (
     &   'N', D, D, 1.0d0, M, D, uprrhvqt(:,3), 1, 0.0d0, 
     &   uprrhvqt(:,5), 1
     &   )

! rho0 = <rh,r>
         rho0  = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
         k     = 0

         nrm2r = DNRM2(D, uprrhvqt(:,3), 1)

! ON FORCE UNE ITERATION
         nrm2r = nrm2r + STOPTOL

! BOUCLE PRINCIPALE
         do while(k < 2*D .and. nrm2r > STOPTOL)
            k = k + 1
! sigma = <rh,v>
            sigma = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,5), 1)

            if(ABS(rho0)  <= LIMIT .or. ABS(sigma) <= LIMIT) then
               err = 1
               return
            endif 

            alpha = rho0/sigma

! q = u - alpha*v
            call DCOPY(D, uprrhvqt(:,1), 1, uprrhvqt(:,6), 1)
            call DAXPY(D, -alpha, uprrhvqt(:,5), 1, uprrhvqt(:,6),1)

! t = u + q
            call DCOPY(D, uprrhvqt(:,1), 1, uprrhvqt(:,7), 1)
            call DAXPY(D, 1.0d0, uprrhvqt(:,6), 1, uprrhvqt(:,7), 1)

! x = x + alpha*t
            call DAXPY(D, alpha, uprrhvqt(:,7), 1, invM(:,i),1)

! u = R*t
            call dgemv
     &      (
     &      'N', D, D, 1.0d0, M, D, uprrhvqt(:,7), 1, 0.0d0, 
     &      uprrhvqt(:,1), 1
     &      )

!r = r - alpha*u 
            call DAXPY(D,-alpha, uprrhvqt(:,1), 1, uprrhvqt(:,3), 1)

! rho1 = <rh,r>
            rho1  = DDOT(D, uprrhvqt(:,4), 1, uprrhvqt(:,3), 1)
            beta = rho1/rho0
            rho0 = rho1

! u = r + beta*q
            call DCOPY(D, uprrhvqt(:,3), 1, uprrhvqt(:,1), 1)
            call DAXPY(D, beta, uprrhvqt(:,6), 1, uprrhvqt(:,1), 1)

! p = u + beta*q + beta**2.0d0*p
            call DSCAL(D, beta*beta, uprrhvqt(:,2), 1)
            call DAXPY(D, beta, uprrhvqt(:,6), 1, uprrhvqt(:,2), 1)
            call DAXPY(D, 1.0d0, uprrhvqt(:,1), 1, uprrhvqt(:,2), 1)

! v = M*p
            call dgemv
     &      (
     &      'N', D, D, 1.0d0, M, D, uprrhvqt(:,2), 1, 0.0d0, 
     &      uprrhvqt(:,5), 1
     &      )

            nrm2r = DNRM2(D, uprrhvqt(:,3), 1)
         enddo

         if(nrm2r > STOPTOL) then 
            err = 1
            return
         else
            err = 0
         endif
      enddo 

! COPIE DE L'INVERSE SUR M
      M = invM

! DESALLOCATION 
      deallocate(uprrhvqt)
      nullify(uprrhvqt)

      deallocate(invM)
      nullify(invM)

      return
      end subroutine DCGSINV
!======================================================================!
!                                                                      !
!======================================================================!
! INVERSION DESTRUCTIVE A UTILISER AVEC DISCERNEMENT.
! C'EST PAS SUPER STABLE..., C'EST BETE ET MECHANT..., BOUM! POW! POUF!
! EN D'AUTRES MOTS, LES METHODES ITERATIVES PRECEDENTES FONT 
! UN MEILLEUR TRAVAIL.
      subroutine DINVERSE(D, M, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(inout) :: M
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k 
      double precision                          :: Mii
      double precision                          :: Mji
      double precision, dimension(:,:), pointer :: invM   => NULL()
      double precision, dimension(:), pointer   :: rowTmp => NULL()


! VERIFICATION 
      if(D < 1)then 
         err = 1 
         return 
      endif

      if(D == 1)then 
         if(ABS(M(1,1)) > LIMIT)then
            M(1,1) = 1.0d0/M(1,1)
            err = 0
         else
            err = 1
         endif

         return
      endif 

! ALLOCATION
      allocate(invM(D,D), stat = err)
      if(err /= 0) return

      allocate(rowTmp(D), stat = err)
      if(err /= 0) return

! INITIALISATION
      invM = 0.0d0
      do i = 1, D
         invM(i,i) = 1.0d0
      enddo

! ATTENTION C'EST UNE INVERSION DESTRUCTIVE
      do i = 1, D
         if(ABS(M(i,i)) <= 1.0d-8)then
            k = i+1
! RECHERCHE D'UN AUTRE PIVOT
            do while(k <= D .and. 
     &               ABS(M(k,i)) <= ABS(M(i,i)))
               k = k +1
            enddo

            if(k <= D)then
               rowTmp(:) = M(i,:);
               M(i,:)    = M(k,:);
               M(k,:)    = rowTmp(:) ;

               rowTmp(:) = invM(i,:);
               invM(i,:) = invM(k,:);
               invM(k,:) = rowTmp(:);
            else
! DANS LE PIRE DES CAS
!                M(i,i) = 1.0D-8;
               M(i,i) = sign(1.0d-8,M(i,i))
            endif
         endif
! PERTURBATION DU PIVOT
         Mii = M(i,i) + sign(1.0d-13,M(i,i))
!          Mii = M(i,i) + 1.0d-13 

! CALCUL DE L'INVERSE AVEC L'ELIMINATION DE GAUSS-JORDAN
         M(i,i:D)  = M(i,i:D)/Mii;
         invM(i,:) = invM(i,:)/Mii;

         do j = 1, i-1
            Mji = M(j,i);
            M(j,i:D)  = M(j,i:D) - Mji*M(i,i:D);
            invM(j,:) = invM(j,:) - Mji*invM(i,:);
         enddo

         do j = i+1, D 
            Mji = M(j,i);
            M(j,i:D)  = M(j,i:D) - Mji*M(i,i:D);
            invM(j,:) = invM(j,:) - Mji*invM(i,:);
         enddo
      enddo 

! COPIE DE L'INVERSE SUR M
      M = invM

! DESALLOCATION
      deallocate(invM)
      nullify(invM)

      deallocate(rowTmp)
      nullify(rowTmp)

      return
      end subroutine DINVERSE
!======================================================================!
!                                                                      !
!======================================================================!
! INVERSION DESTRUCTIVE A UTILISER AVEC DISCERNEMENT.
! C'EST PAS SUPER STABLE..., C'EST BETE ET MECHANT..., BOUM! POW! POUF!
! EN D'AUTRES MOTS, LES METHODES ITERATIVES PRECEDENTES FONT 
! UN MEILLEUR TRAVAIL.
      subroutine DLUINVERSE(D, M, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(inout) :: M
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      double precision, dimension(:,:), pointer :: invM   => NULL()
      double precision, dimension(:), pointer   :: rowTmp => NULL()


! VERIFICATION 
      if(D < 1)then 
         err = 1 
         return 
      endif

      if(D == 1)then 
         if(ABS(M(1,1)) > LIMIT)then
            M(1,1) = 1.0d0/M(1,1)
            err = 0
         else
            err = 1
         endif

         return
      endif 

! ALLOCATION
      allocate(invM(D,D), stat = err)
      if(err /= 0) return

      allocate(rowTmp(D), stat = err)
      if(err /= 0) return

! FACTORISATION LU
      CALL DLUFACTORIZE(D, M, err)

! INITIALISATION
      rowTmp = 0.0d0
! ATTENTION C'EST UNE INVERSION DESTRUCTIVE
      do i = 1, D
         rowTmp(i) = 1.0d0
         CALL DLUSOLVE(D, M, invM(1:D,i), rowTmp(1:D), err)
         rowTmp(i) = 0.0d0
      enddo 

! COPIE DE L'INVERSE SUR M
      M = invM

! DESALLOCATION
      deallocate(invM)
      nullify(invM)

      deallocate(rowTmp)
      nullify(rowTmp)

      return
      end subroutine DLUINVERSE
!======================================================================!
!                                                                      !
!======================================================================!
! FACTORISATION LU DESTRUCTIVE SANS PERMUTATION 
! A UTILISER AVEC DISCERNEMENT.
      subroutine DLUFACTORIZE(D, LU, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(inout) :: LU
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k 

      double precision                          :: LUDD
      double precision                          :: LUii
      double precision                          :: LUij
      double precision                          :: LUji

! VERIFICATION 
      if(D <= 1)then 
         err = 1 
         return 
      endif

! ATTENTION C'EST UNE FACTORISATION DESTRUCTIVE
      if(ABS(LU(1,1)) <= LIMIT) then 
         err = 1
         return
      endif 

      do i = 2, D
         LU(1,i) = LU(1,i)/LU(1,1)
      enddo

      do i = 2, D-1
         LUii = 0.0d0
         do k = 1, i-1
            LUii = LUii + LU(i,k)*LU(k,i)
         enddo
         LU(i,i) = LU(i,i) - LUii

         if(ABS(LU(i,i)) <= LIMIT) then 
            err = 1
            return
         endif 

         do j = i+1, D
            LUji = 0.0d0
            do k = 1, i-1
               LUji = LUji + LU(j,k)*LU(k,i)
            enddo
            LU(j,i) = LU(j,i) - LUji

            LUij = 0.0d0
            do k = 1, i-1
               LUij = LUij + LU(i,k)*LU(k,j)
            enddo
            LU(i,j) = LU(i,j) - LUij
            LU(i,j) = LU(i,j)/LU(i,i)
         enddo
      enddo
      LUDD = 0.0d0
      do k = 1, D-1
         LUDD = LUDD + LU(D,k)*LU(k,D)
      enddo
      LU(D,D) = LU(D,D) - LUDD

      if(ABS(LU(D,D)) <= LIMIT) then 
         err = 1
         return
      endif 

      err = 0
      return
      end subroutine DLUFACTORIZE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DLUSOLVE(D, LU, x, b, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(in)    :: LU
      double precision, dimension(:), intent(out)     :: x
      double precision, dimension(:), intent(in)      :: b
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j

      double precision                          :: LUiX

! VERIFICATION 
      if(D <= 1)then 
         err = 1 
         return 
      endif

      err = 0 
      i   = 0
      do while(i < D .and. err == 0)
         i = i + 1
         if(ABS(LU(i,i)) < LIMIT) err = 1
      enddo 
      if(err /= 0) return

! RESOLUTION DECENDANTE
      x(1) = b(1)/LU(1,1)
      do i = 2, D
         LUiX = 0.0d0
         do j = 1, i-1
            LUiX = LUiX + LU(i,j)*x(j)
         enddo
         x(i) = (b(i)-LUiX)/LU(i,i)
      enddo

! RESOLUTION ASCENDANTE
      do i = D-1, 1, -1
         LUiX = 0.0d0
         do j = i+1, D
            LUiX = LUiX + LU(i,j)*x(j)
         enddo 
         x(i) = x(i) - LUiX
      enddo

      err = 0
      return
      end subroutine DLUSOLVE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DLUITERREF(D, W1, W2, M, x, b, n, tol, err)
!  ITERATIVE REFINEMENT OF JAMES H. WILKINSON
!     ARGUMENTS : 
!                 D EST LA DIMENSION DE LA MATRICE
!                 W1, W2 SONT DES VECTEURS DE TRAVAIL
!                 M EST LA FACTORISATION LU DE LA MATRICE 
!                 x EST LA SOLUTION
!                 b EST LE MEMBRE DE DROITE
!                 n EST LE NOMBRE D'ITERATION MAXIMUM
!                 tol EST LA TOLERANCE SUR LA NORME INFINI DU RESIDU
      implicit none 

! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:), intent(inout)   :: W1
      double precision, dimension(:), intent(inout)   :: W2
      double precision, dimension(:,:), intent(in)    :: M
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(in)      :: b
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: tol
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j
      double precision                          :: norm

! INITIALISATION
      W1 = 1.0d0
      W2 = 0.0d0
      i = 0
      norm = 1.0d0

! RESOLUTION LU STANDARD
      call DLUSOLVE(D, M, x, b, err)

! ITERATIVE REFINEMENT ALGORITHM 
      do while(i < n .and. norm > tol)
         i = i + 1
!  1) COMPUTE THE RESIDUAL r = b-Mx_m 
         do j = 1, D-1
!       COMPUTE U*x = y
            W1(j) = sum(M(j,j+1:D)*x(j+1:D)) + x(j)
!       COMPUTE L*y = r
            W2(j) = sum(M(j,1:j)*W1(1:j))
         enddo
         W1(D) = x(D)
         W2(D) = sum(M(D,1:D)*W1(1:D))

         W1 = b - W2
         norm =  DNRMINF(D,W1)

!  2) SOLVE THE SYSTEM
         call DLUSOLVE(D, M, W2, W1, err)

!  3) ADD THE CORRECTION
         x = x + W2

      enddo

      err =0 

      end subroutine DLUITERREF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RESCALEMAT(D, M, L, R, err)
!     RESCALING DE LA MATRICE 
!     ARGUMENTS : 
!                 D EST LA DIMENSION DE LA MATRICE
!                 M EST LA MATRICE A METTRE A L ECHELLE
!                 L EST LE VECTEUR REPRESENTANT D_1
!                 R EST LE VECTEUR REPRESENTANT D_2
!     ATTENTION :   
!                 SEULEMENT LA MATRICE EST MISE A L ECHELLE. IL
!                 FAUT FAIRE LES OPERATIONS SUR x et b PAR APRES. 
      implicit none 

! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:,:), intent(inout) :: M
      double precision, dimension(:), intent(inout)   :: L
      double precision, dimension(:), intent(inout)   :: R
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j 
      double precision                          :: DDUM
      
! INITIALISATION
      call DZEROS(D,L)
      call DZEROS(D,R)

! 1) TROUVE LES MAX SUR LES LIGNES ET COLONNES DE M EN VALEUR ABSOLUE
       do j = 1, D
         do i = 1, D
            DDUM = SQRT(ABS(M(i,j)))
! LIGNES            
            if(DDUM > L(i)) L(i) = DDUM
! COLONNES            
            if(DDUM > R(j)) R(j) = DDUM
         enddo
      enddo
      
! !     LIGNES            
!       L = maxval(abs(M),2)
!       L = sqrt(L)
! !     COLONNES  
!       R = maxval(abs(M),1)
!       R = sqrt(R)

! 2) Application sur M => inv(D1_hat)*M*inv(D2_hat) 
      do i = 1, D
         M(1:D,i) = M(:,i)/(L*R(i))
      enddo

      err =0 

      end subroutine RESCALEMAT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DLLTFACTORIZE(D,L,err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:), intent(inout)   :: L
      integer, intent(out)                            :: err

! NOTE : 
! LA MATRICE L EST UNE MATRICE DENSE TRIANGULAIRE INFERIEURE.
! LE FORMAT D'EMMAGASINNAGE DOIT ETRE FAIT AVEC LA RELATION SUIVANTE :
! L(i,j) = L((i-1)*i/2 + j), i >= j

! VARIABLES
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: k 

      integer                                   :: ii
      integer                                   :: jj
      integer                                   :: jk
      integer                                   :: ik
      integer                                   :: ij 

      double precision                          :: Lii2
      double precision                          :: Lij

! VERIFICATION 
      if(D <= 1)then 
         err = 1 
         return 
      endif

! FACTORISATION
      L(1) = DSQRT(L(1))
      if(ABS(L(1)) < LIMIT) then
         err = 1
         return
      endif
      do i = 2, D
         do j = 1,i-1;
            ij = (i-1)*i/2 + j
            jj = (j-1)*j/2 + j
            
            Lij = 0.0
            do k= 1,j-1
               ik = (i-1)*i/2 + k
               jk = (j-1)*j/2 + k
               Lij = Lij + L(ik)*L(jk);
            enddo
            L(ij) = (L(ij)-lij)/L(jj);
         enddo 
      
         Lii2 = 0.0
         do k = 1,i-1
            ik = (i-1)*i/2 + k
            Lii2 = Lii2 + L(ik)**2.0d0;
         enddo
         ii = (i-1)*i/2 + i
         L(ii) = DSQRT(L(ii) - lii2)

         if(ABS(L(ii)) < LIMIT)then
            err = 1
            return
         endif
      enddo

      err = 0
      return
      end subroutine DLLTFACTORIZE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DLLTSOLVE(D, L, x, b, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: D
      double precision, dimension(:), intent(in)      :: L
      double precision, dimension(:), intent(out)     :: x
      double precision, dimension(:), intent(in)      :: b
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i
      integer                                   :: j

      integer                                   :: DD
      integer                                   :: ii
      integer                                   :: ij 
      integer                                   :: ji

! VERIFICATION 
      if(D <= 1)then 
         err = 1 
         return 
      endif

      err = 0 
      i   = 0
      do while(i < D .and. err == 0)
         i = i + 1
         ii = (i-1)*i/2 + i
         if(ABS(L(ii)) < LIMIT) err = 1
      enddo 
      if(err /= 0) return

! RESOLUTION DECENDANTE
      x(1) = b(1)/L(1)
      do i = 2, D
         x(i) = b(i)
         do j = 1, i-1
            ij = (i-1)*i/2 + j
            x(i) = x(i) - L(ij)*x(j)
         enddo
         ii = (i-1)*i/2 + i
         x(i) = x(i)/L(ii)
      enddo

! RESOLUTION ASCENDANTE
      DD = (D-1)*D/2 + D
      x(D) = x(D)/L(DD)
      do i = D-1, 1, -1
         do j = i+1, D
            ji = (j-1)*j/2 + i ! PAR SYMETRIE
            x(i) = x(i) - L(ji)*x(j)
         enddo 
         ii = (i-1)*i/2 + i
         x(i) = x(i)/L(ii)
      enddo

      err = 0
      end subroutine DLLTSOLVE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCRSGEMV(TN, RowDim, Val, RowPtr, ColInd, x, y)
      implicit none 
! ARGUMENTS
      character(len=1), intent(in)                    :: TN
      integer, intent(in)                             :: RowDim
      double precision, dimension(:), intent(in)      :: Val
      integer, dimension(:), intent(in)               :: RowPtr
      integer, dimension(:), intent(in)               :: ColInd
      double precision, dimension(:), intent(in)      :: x
      double precision, dimension(:), intent(out)     :: y

! VARIABLES
      integer                                         :: i
      integer                                         :: j 
      integer                                         :: jj
      double precision                                :: ddum
      
! NOTE : POUR LE MOMENT, C'EST UN WRAPPER, MAIS CA OFFRE LA POSSIBILITE 
! D'IMPLEMENTER CA PROPRE SOUS-ROUTINE

!       call MKL_DCSRGEMV(TN , RowDim, Val, RowPtr, ColInd, x, y)
      if(TN == 'N')then
         do i = 1, RowDim
            ddum = 0.0d0           
            do j = RowPtr(i), RowPtr(i+1)-1
               jj = ColInd(j) 
               ddum = ddum + Val(j)*x(jj)
            enddo
            y(i) = ddum
         enddo
         
      else
         call DZEROS(RowDim,y)      
         do i = 1, RowDim
            ddum = x(i)
            do j = RowPtr(i), RowPtr(i+1)-1
               jj = ColInd(j) 
               y(jj) = y(jj) + Val(j)*ddum
            enddo
         enddo
      endif


      return
      end subroutine DCRSGEMV
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine APRBTBU(TN,ARowDim,AVal,ARowPtr,AColInd,r,PI,u,v)
!       implicit none
! ! ARGUMENT(S)
!       character(len=1), intent(in)                          :: TN
!       integer, intent(in)                                   :: ARowDim
!       double precision, dimension(:), intent(in)            :: AVal
!       integer, dimension(:), intent(in)                     :: ARowPtr
!       integer, dimension(:), intent(in)                     :: AColInd
!       double precision, intent(in)                          :: r
!       type(ZD11_type), intent(in)                           :: PI
!       double precision, dimension(:), intent(in)            :: u
!       double precision, dimension(:), intent(out)           :: v
! 
! ! VARIABLES
!       integer                                :: i
!       integer                                :: ii
!       integer                                :: jj
! 
! ! CORPS DE LA FONCTION
! ! Calcul de v = (A + rBtB)u
!       call DZEROS(PI%m, v)
!       
! ! v = Bu (ici on est dans v(ii) ii > ARowDim) 
!       do i = 1, PI%ne
!          ii = PI%row(i)
!          jj = PI%col(i)
! 
!          if(ii /= jj)then
!             v(ii) = v(ii) + u(jj)*PI%val(i)
!          endif
!       enddo
! 
! ! v = Au
!       call DCRSGEMV(TN, ARowDim, AVal, ARowPtr, AColInd, u, v)
! 
! ! v = rBtBu (ICI ON EST DANS v(ii), ii<=ARowDim et v(jj), jj>ARowDim) 
!       do i = 1, PI%ne
!          jj = PI%row(i)
!          ii = PI%col(i)
! 
!          if(ii /= jj)then
!             v(ii) = v(ii) + r*v(jj)*PI%val(i)
!          endif
!       enddo
! 
!       return
!       end subroutine APRBTBU   
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine BUORBTU(TN,PI,u,Bu)
!       implicit none
! ! ARGUMENT(S)
!       character(len=1), intent(in)                          :: TN
!       type(ZD11_type), intent(in)                           :: PI
!       double precision, dimension(:), intent(in)            :: u
!       double precision, dimension(:), intent(out)           :: Bu
! 
! ! VARIABLES
!       integer                                :: i
!       integer                                :: ii
!       integer                                :: jj
!  
! ! CORPS DE LA FONCTION
!       call DZEROS(PI%m, Bu)
!       
!       select case(TN)
!       case('T')
!          do i = 1, PI%ne
!             jj = PI%row(i)
!             ii = PI%col(i)
! 
!             if(ii /= jj)then
!                Bu(ii) = Bu(ii) + u(jj)*PI%val(i)
!             endif
!          enddo
! 
!       case default
!          do i = 1, PI%ne
!             ii = PI%row(i)
!             jj= PI%col(i)
! 
!             if(ii /= jj)then
!                Bu(ii) = Bu(ii) + u(jj)*PI%val(i)
!             endif
!          enddo
!       end select
!      
!       return
!       end subroutine BUORBTU  
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine ABTBU(TN,ARowDim,AVal,ARowPtr,AColInd,PI,u,v)
!       implicit none
! ! ARGUMENT(S)
!       character(len=1), intent(in)                          :: TN
!       integer, intent(in)                                   :: ARowDim
!       double precision, dimension(:), intent(in)            :: AVal
!       integer, dimension(:), intent(in)                     :: ARowPtr
!       integer, dimension(:), intent(in)                     :: AColInd
!       type(ZD11_type), intent(in)                           :: PI
!       double precision, dimension(:),intent(in)             :: u
!       double precision, dimension(:), intent(out)           :: v
! 
! ! VARIABLES
!       integer                                :: i
!       integer                                :: ii
!       integer                                :: jj
! 
! ! CORPS DE LA FONCTION
! ! Calcul de [v1] = [A Bt] [u1]
! !           [v2] = [B  0] [u2]
!       call DZEROS(PI%m, v)
! 
! ! v1 = Au1
!       call DCRSGEMV(TN, ARowDim, AVal, ARowPtr, AColInd, u, v)
!       
! ! v1 = v1 + Btv2
!       do i = 1, PI%ne
!          jj = PI%row(i)
!          ii = PI%col(i)
! 
!          if(ii /= jj)then
!             v(ii) = v(ii) + u(jj)*PI%val(i)
!          endif
!       enddo
! 
! ! v2 = Bu1
!       do i = 1, PI%ne
!          ii = PI%row(i)
!          jj = PI%col(i)
! 
!          if(ii /= jj)then
!             v(ii) = v(ii) + u(jj)*PI%val(i)
!          endif
!       enddo
! 
!       return
!       end subroutine ABTBU  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DVWMUWPU(n, u, v, w)
      implicit none 
! ARGUMENT(S)
      integer, intent(in), optional                   :: n
      double precision, dimension(:), intent(inout)   :: u
      double precision, dimension(:), intent(inout)   :: v
      double precision, dimension(:), intent(in)      :: w

! VARIABLE 
      integer                                         :: i 
! u = (v-u)w + u = vw - uw + u

! v = v - u
      call DAXPY(n, -1.0d0, u, 1, v, 1)
! v = v * w
      do i = 1, n
         v(i) = v(i) * w(i)
      enddo 
! u = u+v
      call DAXPY(n, 1.0d0, v, 1, u, 1)
! v = u
      call DCOPY(n, u, 1, v, 1)
      return
      end subroutine DVWMUWPU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NORMALIZE(n, x, xMin, xMax)
      implicit none 
! ARGUMENT(S)      
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(inout)   :: x
      double precision, intent(in)                    :: xMin
      double precision, intent(in)                    :: xMax

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION 
      if(xMin > xMax) return

! ON NORMALISE x ENTRE xMIN ET xMAX
      do k = 1, n
         if(x(k) < xMin)then
            x(k) = xMin
         elseif(x(k) > xMax)then
            x(k) = xMax
         endif
      enddo 

      return
      end subroutine NORMALIZE
!======================================================================!
!                                                                      !
!======================================================================!
!       SUBROUTINE INIT_RANDOM_SEED()
!          INTEGER :: i, n, clock
!          INTEGER, DIMENSION(:), ALLOCATABLE :: seed
!          
!          CALL RANDOM_SEED(size = n)
!          ALLOCATE(seed(n))
!          
!          CALL SYSTEM_CLOCK(COUNT=clock)
!          
!          seed = clock + 37 * (/ (i - 1, i = 1, n) /)
!          CALL RANDOM_SEED(PUT = seed)
!          
!          DEALLOCATE(seed)
!       END SUBROUTINE
!======================================================================!
!                                                                      !
!======================================================================!
! source : http://gcc.gnu.org/onlinedocs/gfortran/RANDOM_005fSEED.html#RANDOM_005fSEED
      subroutine INIT_RANDOM_SEED()
      implicit none
      integer, allocatable :: seed(:)
      integer :: i, n, un, istat, dt(8), pid, t(2), s
      integer(8) :: count, tms
      
      call random_seed(size = n)
      allocate(seed(n))
! First try if the OS provides a random number generator
      un = 666
      open
     &   (
     &   unit=un, file="/dev/urandom", access="stream", 
     &   form="unformatted", action="read", status="old", 
     &   iostat=istat
     &   )
     
      if (istat == 0) then
         read(un) seed
         close(un)
      else
         ! Fallback to XOR:ing the current time and pid. The PID is
         ! useful in case one launches multiple instances of the same
         ! program in parallel.
         call system_clock(count)
         if (count /= 0) then
            t = transfer(count, t)
         else
            call date_and_time(values=dt)
            tms = (dt(1) - 1970) * 365_8 * 24 * 60 * 60 * 1000 
     &            + dt(2) * 31_8 * 24 * 60 * 60 * 1000 
     &            + dt(3) * 24 * 60 * 60 * 60 * 1000 
     &            + dt(5) * 60 * 60 * 1000 
     &            + dt(6) * 60 * 1000 + dt(7) * 1000 
     &            + dt(8)
            t = transfer(tms, t)
         end if
         s = ieor(t(1), t(2))
         pid = getpid() + 1099279 ! Add a prime
         s = ieor(s, pid)
         if (n >= 3) then
            seed(1) = t(1) + 36269
            seed(2) = t(2) + 72551
            seed(3) = pid
            if (n > 3) then
               seed(4:) = s + 37 * (/ (i, i = 0, n - 4) /)
            end if
         else
            seed = s + 37 * (/ (i, i = 0, n - 1 ) /)
         end if
      end if
      call random_seed(put=seed)
      end subroutine INIT_RANDOM_SEED
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function PolyNewton(N,xi,x,DD)
      implicit none
! ARGUMENT
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: xi
      double precision, intent(in)                 :: x
      double precision, dimension(:), intent(inout):: DD
      
! VARIABLE
      integer                                      :: i 
      integer                                      :: j 
      double precision                             :: dx
      
! CORPS DE LA FONCTION 
      PolyNewton = DD(1)
      dx = 1.0d0
      
      do i = 1, N-1       
         dx         = dx*(x-xi(i))
         PolyNewton = PolyNewton + DD(i+1)*dx
      enddo

      return 
      end function PolyNewton    
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DPolyNewton(N,xi,x,DD)
      implicit none
! ARGUMENT
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: xi
      double precision, intent(in)                 :: x
      double precision, dimension(:), intent(inout):: DD
      
! VARIABLE
      integer                                      :: i 
      integer                                      :: j 
      integer                                      :: k 
      double precision                             :: dx
      double precision                             :: sdx
      
! CORPS DE LA FONCTION 
      DPolyNewton = 0.0d0
      
      do k = 1, N-1
         sdx = 0.0d0
         
         do i = 1, k
            dx  = 1.0d0
            do j = 1, k
               if(j/=i) dx = dx*(x-xi(j))
            enddo 
            sdx = sdx + dx
         enddo

         DPolyNewton = DPolyNewton + DD(k+1)*sdx
      enddo

      return 
      end function DPolyNewton      
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine DivDiff(N,xi,yi,DD)
      implicit none
! ARGUMENT
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: xi
      double precision, dimension(:), intent(in)   :: yi
      double precision, dimension(:), intent(inout):: DD
      
! VARIABLE
      integer                                      :: i 
      integer                                      :: j 
      
! CALCUL DE LA TABLE DES DIFFERENCES DIVISEES DD
      call DCOPY(N, yi, 1, DD, 1)
      
      do i = 1, N-1
         do j = N, i+1, -1
            DD(j) = (DD(j)-DD(j-1))/(xi(j)-xi(j-i))
         enddo
      enddo
      
      return 
      end subroutine DivDiff
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine DivDiffAdd(N, xi, yi, DD)
      implicit none
! ARGUMENT
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: xi
      double precision, dimension(:), intent(in)   :: yi    
      double precision, dimension(:), intent(inout):: DD
      
! VARIABLE
      integer                                      :: i 
      double precision                             :: ddum
      double precision                             :: dtmp
      
! AJOUT DE NN POINTS A LA TABLE DES DIFFERENCES DIVISEES DD
! N EST LA LONGUEUR TOTALE DE LA TABLE.
! ASSERTION : LA TABLE DES DIFFERENCES DIVISEES DD EST BIEN INITIALISEE.
! ASSERTION : LE NOUVEAU POINT A AJOUTER EST AU DEBUT DES XI ET YI.
! EN D'AUTRES MOTS VOUS AVEZ APPELE DividedDifference AVANT.   
      ddum  = DD(1)
      DD(1) = yi(1)
      
      do i = 2, N
         dtmp  = DD(i)
         DD(i) = (ddum-DD(i-1))/(xi(i)-xi(1))
         ddum  = dtmp
      enddo
      
      return 
      end subroutine DivDiffAdd       
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function WeightAverage(g, nbWeight, Weight)
! ARGUMENTS
      double precision, dimension(:), intent(in)   :: g
      integer, intent(in)                          :: nbWeight
      double precision, dimension(:), intent(in)   :: Weight
      
! VARIABLES
      double precision                             :: TotalWeight
      integer                                      :: i
      
! CORPS DE LA FONCTION 
      WeightAverage = 0.0d0
      TotalWeight   = 0.0d0
      do i = 1, nbWeight
         WeightAverage = WeightAverage + Weight(i)*g(i)
         TotalWeight   = TotalWeight + Weight(i)
      enddo
      
      WeightAverage = WeightAverage/TotalWeight
      
      return 
      end function WeightAverage      
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function WRMSNRM(N,G,WT)
      implicit none 
! ARGUMENTS
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: G
      double precision, dimension(:), intent(in)   :: WT
      
! VARIABLES
      integer                                   :: i 
      double precision                          :: DSCALE
      double precision                          :: DRATIO
      double precision                          :: DSUM
      
      DSUM   = 1.0d0
      DSCALE = 0.0d0
 
! CETTE VERSION DIFFERE DE CELLE FOURNIE PAR PETZOLD.
! ICI, J'ADOPTE UNE APPROCHE BLAS DE LA NORME POUR REDUIRE LA COMPLEXITE.
      do i = 1, N
         if(G(i) /= 0.0d0)then 
            DRATIO = ABS(G(i)*WT(i))
            if(DSCALE < DRATIO)then 
               DSUM   = 1.0d0 + DSUM*(DSCALE/DRATIO)**2.0d0
               DSCALE = DRATIO
            else
               DSUM   = DSUM + (DRATIO/DSCALE)**2.0d0
            endif
         endif
      enddo         
         
      WRMSNRM = DSCALE*SQRT(DSUM/N)
      
      return
      end function WRMSNRM
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DNRMP(N,G,P)
      implicit none 
! ARGUMENTS
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: G
      double precision, intent(in)                 :: P
      
! VARIABLES
      integer                                   :: i 
      double precision                          :: DSCALE
      double precision                          :: DABSGI
      double precision                          :: DSUM
      
      DSUM   = 1.0d0
      DSCALE = 0.0d0
 
! ICI, J'ADOPTE UNE APPROCHE BLAS DE LA NORME.
      do i = 1, N
         if(G(i) /= 0.0d0)then 
            DABSGI = ABS(G(i))
            if(DSCALE < DABSGI)then 
               DSUM   = 1.0d0 + DSUM*(DSCALE/DABSGI)**P
               DSCALE = DABSGI
            else
               DSUM   = DSUM + (DABSGI/DSCALE)**P
            endif
         endif
      enddo         
         
      DNRMP = DSCALE*(DSUM)**(1.0d0/P)
      
      return
      end function DNRMP      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function IDICHOSEARCH(VAL,TBL,FINDEX,LINDEX)
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: VAL
      integer, dimension(:), intent(in)         :: TBL
      integer, intent(in)                       :: FINDEX
      integer, intent(in)                       :: LINDEX
      
! VARIABLES
      integer                                   :: FID
      integer                                   :: LID
      integer                                   :: CID
      integer                                   :: INC
      
! RECHERCHE DICOTOMIQUE
      FID = FINDEX
      LID = LINDEX + 1
      INC = (LID - FID)/2
      CID = FID + INC

      do while ((INC /= 0) .and. (TBL(CID) /= VAL))

         if( TBL(CID) < VAL)then
             FID = CID
         else
             LID = CID
         endif

         INC = (LID - FID)/2
         CID = FID + INC
      enddo   
      
! RETOUR DE L'INDICE RECHERCHE
      if (TBL(CID) == VAL)then
         IDICHOSEARCH = CID
      else
         IDICHOSEARCH = 0
      endif
      
      return
      end function IDICHOSEARCH   
!======================================================================!
!                                                                      !
!======================================================================!     
      integer function DDICHOSEARCH(VAL,TBL,FINDEX,LINDEX)
      implicit none 
! ARGUMENTS
      double precision, intent(in)              :: VAL
      double precision, dimension(:), intent(in):: TBL
      integer, intent(in)                       :: FINDEX
      integer, intent(in)                       :: LINDEX
      
! VARIABLES
      integer                                   :: FID
      integer                                   :: LID
      integer                                   :: CID
      integer                                   :: INC
      
! RECHERCHE DICOTOMIQUE
      FID = FINDEX
      LID = LINDEX + 1
      INC = (LID - FID)/2
      CID = FID + INC

      do while ((INC /= 0) .and. (TBL(CID) /= VAL))

         if( TBL(CID) < VAL)then
             FID = CID
         else
             LID = CID
         endif

         INC = (LID - FID)/2
         CID = FID + INC
      enddo   
      
! RETOUR DE L'INDICE RECHERCHE
      if (TBL(CID) == VAL)then
         DDICHOSEARCH = CID
      else
         DDICHOSEARCH = 0
      endif
      
      return
      end function DDICHOSEARCH   
!======================================================================!
!                                                                      !
!======================================================================!
      end module BlasAddonsMod