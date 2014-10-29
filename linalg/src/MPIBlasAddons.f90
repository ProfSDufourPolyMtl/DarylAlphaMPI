      module MPI_BlasAddonsMod
      use BlasAddonsMod
      use MPI
      implicit none 
      
      contains
!======================================================================!
!                                                                      !
!======================================================================! 
      double precision function MPI_DDOT(N, X, Y, WEIGHT, SHARE_PART)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: X
      double precision, dimension(:), intent(inout)   :: Y
      integer, dimension(:), intent(inout)            :: WEIGHT
      integer, dimension(:), intent(inout)            :: SHARE_PART
      
! VARIABLES
      integer                                         :: i 
      double precision                                :: dsum
      double precision                                :: ddum
      logical                                         :: ldum
      integer                                         :: err
      
! CORPS DE LA FONCTION
! DDOT LOCAL
      ddum = 0.0d0
      do i = 1, N
         ldum = (WEIGHT(i) > 1) .and. (SHARE_PART(i) > 0)
         ldum = ldum               .or.  (WEIGHT(i) == 1)
      
         if(ldum) ddum = ddum + X(i)*Y(i)
      enddo
      
! COMMUNICATION 
!       dsum = 0.0d0
      call MPI_ALLREDUCE
     &   (
     &   ddum, dsum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, err
     &   )
     
      MPI_DDOT = dsum
      return 
      end function MPI_DDOT
!======================================================================!
!                                                                      !
!======================================================================! 
      double precision function MPI_DNRMINF(N,X)
      implicit none 

! ARGUMENT(S)
      integer, intent(in)                       :: N
      double precision, dimension(:), intent(in):: X

! VARIABLE(S)
      integer                                   :: i            = 0
      double precision                          :: ddum         = 0.0d0
      double precision                          :: dmax         = 0.0d0
      integer                                   :: err

! CORPS DE LA FONCTION
! DNRMINF LOCAL  
      ddum = DNRMINF(N,X)
      
! COMMUNICATION
!       dmax = 0.0d0
      call MPI_ALLREDUCE
     &   (
     &   ddum, dmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, err
     &   )
     
      MPI_DNRMINF = dmax

      return
      end function MPI_DNRMINF
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function MPI_WRMSNRM(N,X,WT,WEIGHT,SHARE_PART)
      implicit none 
! ARGUMENTS
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: X
      double precision, dimension(:), intent(in)   :: WT
      integer, dimension(:), intent(inout)         :: WEIGHT
      integer, dimension(:), intent(inout)         :: SHARE_PART
      
! VARIABLES
      integer                                   :: i 
      double precision                          :: DSCALE
      double precision                          :: DRATIO
      double precision                          :: DSUM
      double precision                          :: DDUM
      integer                                   :: ISUM
      integer                                   :: IDUM
      logical                                   :: LDUM
      integer                                   :: err
      
      DSUM   = 1.0d0
      DSCALE = 0.0d0
      IDUM   = 0 
      ISUM   = 0
 
! CETTE VERSION DIFFERE DE CELLE FOURNIE PAR PETZOLD.
! ICI, J'ADOPTE UNE APPROCHE BLAS DE LA NORME POUR REDUIRE LA COMPLEXITE.
      do i = 1, N
         LDUM = (WEIGHT(i) > 1) .and. (SHARE_PART(i) > 0)
         LDUM = LDUM               .or.  (WEIGHT(i) == 1)
         
         if(LDUM) ISUM = ISUM + 1
         
         if(LDUM .and. (X(i) /= 0.0d0))then 
            DRATIO = ABS(X(i)*WT(i))
            
            if(DSCALE < DRATIO)then 
               DSUM   = 1.0d0 + DSUM*(DSCALE/DRATIO)**2.0d0
               DSCALE = DRATIO
            else
               DSUM   = DSUM + (DRATIO/DSCALE)**2.0d0
            endif           
         endif
      enddo         
         
      DSUM = DSUM*(DSCALE**2.0d0)
      
!       DDUM = 0.0d0
!       IDUM = 0.0d0
      
! COMMUNICATION
      call MPI_ALLREDUCE
     &   (
     &   DSUM, DDUM, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, err
     &   )
     
      call MPI_ALLREDUCE
     &   (
     &   ISUM, IDUM, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, err
     &   )
     
      MPI_WRMSNRM = DSQRT(DDUM/IDUM)
      
      return
      end function MPI_WRMSNRM
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function MPI_DNRMP(N,X,P,WEIGHT,SHARE_PART)
      implicit none 
! ARGUMENTS
      integer, intent(in)                          :: N
      double precision, dimension(:), intent(in)   :: X
      double precision, intent(in)                 :: P
      integer, dimension(:), intent(inout)         :: WEIGHT
      integer, dimension(:), intent(inout)         :: SHARE_PART
      
! VARIABLES
      integer                                   :: i 
      double precision                          :: DSCALE
      double precision                          :: DABSGI
      double precision                          :: DSUM
      double precision                          :: DDUM
      logical                                   :: LDUM
      integer                                   :: err
      
      DSUM   = 1.0d0
      DSCALE = 0.0d0
 
! ICI, J'ADOPTE UNE APPROCHE BLAS DE LA NORME.
      do i = 1, N
         LDUM = (WEIGHT(i) > 1) .and. (SHARE_PART(i) > 0)
         LDUM = LDUM               .or.  (WEIGHT(i) == 1)
         LDUM = LDUM               .and. (X(i) /= 0.0d0)
         
         if(LDUM)then 
            DABSGI = ABS(X(i))
            if(DSCALE < DABSGI)then 
               DSUM   = 1.0d0 + DSUM*(DSCALE/DABSGI)**P
               DSCALE = DABSGI
            else
               DSUM   = DSUM + (DABSGI/DSCALE)**P
            endif
         endif
      enddo         
      
      DSUM = DSUM*(DSCALE**P)
!       DDUM = 0.0d0
      
! COMMUNICATION
      call MPI_ALLREDUCE
     &   (
     &   DSUM, DDUM, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, err
     &   )      
      
      MPI_DNRMP = DDUM**(1.0d0/P)
          
      return
      end function MPI_DNRMP      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MPI_DCRSGEMV
     &   (
     &   TN, N, Val, Ptr, Ind, x, y, SHARE_PART, NB_SHARE, DSEND_BUF, 
     &   DRECV_BUF 
     &   )
      implicit none 
! ARGUMENTS  
      character(len=1), intent(in)                    :: TN
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: Val
      integer, dimension(:), intent(in)               :: Ptr
      integer, dimension(:), intent(in)               :: Ind
      double precision, dimension(:), intent(in)      :: x
      double precision, dimension(:), intent(out)     :: y
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF

! VARIABLES
      integer                                         :: i
      integer                                         :: j 
      integer                                         :: jj
      integer                                         :: idum
      integer                                         :: err
      double precision                                :: ddum
      
! INITIALISATION 
      call DZEROS(NB_SHARE,DSEND_BUF)
!       call DZEROS(M,DRECV_BUF)
      
! CORPS DE LA FONCTION
      if(TN == 'N')then
         do i = 1, N
            ddum = 0.0d0           
            do j = Ptr(i), Ptr(i+1)-1
               jj = Ind(j) 
               ddum = ddum + Val(j)*x(jj)
            enddo
            y(i) = ddum
            
            idum = ABS(SHARE_PART(i))
            if(idum /= 0) DSEND_BUF(idum) = ddum
         enddo
         
      else
         call DZEROS(N,y)      
         do i = 1, N
            ddum = x(i)
            do j = Ptr(i), Ptr(i+1)-1
               jj = Ind(j) 
               y(jj) = y(jj) + Val(j)*ddum
               
               idum = ABS(SHARE_PART(jj))
               if(idum > 0) DSEND_BUF(idum) = y(jj)
            enddo
         enddo
      endif
      
! COMMUNICATION 
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, MPI_SUM, 
     &   MPI_COMM_WORLD, err
     &   )
     
! CORRECTION DE LA MULTIPLICATION 
      do i = 1, N
         idum = ABS(SHARE_PART(i))
         if(idum > 0) y(i) = DRECV_BUF(idum)
      enddo

      return
      end subroutine MPI_DCRSGEMV
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function MPI_DCRSNRMINF
     &   (
     &   N, Val, Ptr, Ind, y, SHARE_PART, NB_SHARE, DSEND_BUF, 
     &   DRECV_BUF 
     &   )
      implicit none 
! ARGUMENTS  
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: Val
      integer, dimension(:), intent(in)               :: Ptr
      integer, dimension(:), intent(in)               :: Ind
      double precision, dimension(:), intent(inout)   :: y
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF

! VARIABLES
      integer                                         :: i
      integer                                         :: j 
      integer                                         :: jj
      integer                                         :: idum
      integer                                         :: err
      double precision                                :: ddum
      
! INITIALISATION 
      call DZEROS(NB_SHARE,DSEND_BUF)
      
! CORPS DE LA FONCTION
      do i = 1, N
         ddum = 0.0d0           
         do j = Ptr(i), Ptr(i+1)-1
            ddum = ddum + ABS(Val(j))
         enddo
         y(i) = ddum
         
         idum = ABS(SHARE_PART(i))
         if(idum /= 0) DSEND_BUF(idum) = ddum
      enddo
      
! COMMUNICATION 
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, MPI_SUM, 
     &   MPI_COMM_WORLD, err
     &   )
     
! CORRECTION DE LA MULTIPLICATION 
      ddum = 0.0d0
      do i = 1, N
         idum = ABS(SHARE_PART(i))
         if(idum > 0) y(i) = DRECV_BUF(idum)
         ddum = MAX(ddum,y(i))
      enddo
      
      call MPI_ALLREDUCE
     &   (
     &   ddum, MPI_DCRSNRMINF, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, 
     &   err
     &   )

      return
      end function MPI_DCRSNRMINF 
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function MPI_DCRSNRM1
     &   (
     &   N, Val, Ptr, Ind, y, SHARE_PART, NB_SHARE, DSEND_BUF, 
     &   DRECV_BUF 
     &   )
      implicit none 
! ARGUMENTS  
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: Val
      integer, dimension(:), intent(in)               :: Ptr
      integer, dimension(:), intent(in)               :: Ind
      double precision, dimension(:), intent(inout)   :: y
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF

! VARIABLES
      integer                                         :: i
      integer                                         :: j 
      integer                                         :: jj
      integer                                         :: idum
      integer                                         :: err
      double precision                                :: ddum
      
! INITIALISATION 
      call DZEROS(NB_SHARE,DSEND_BUF)
      
! CORPS DE LA FONCTION
      call DZEROS(N,y)      
      do i = 1, N
         do j = Ptr(i), Ptr(i+1)-1
            jj = Ind(j) 
            y(jj) = y(jj) + ABS(Val(j))
            
            idum = ABS(SHARE_PART(jj))
            if(idum > 0) DSEND_BUF(idum) = y(jj)
         enddo
      enddo
      
! COMMUNICATION 
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, MPI_SUM, 
     &   MPI_COMM_WORLD, err
     &   )
     
! CORRECTION DE LA MULTIPLICATION 
      ddum = 0.0d0
      do i = 1, N
         idum = ABS(SHARE_PART(i))
         if(idum > 0) y(i) = DRECV_BUF(idum)
         ddum = MAX(ddum,y(i))
      enddo
      
      call MPI_ALLREDUCE
     &   (
     &   ddum, MPI_DCRSNRM1, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, 
     &   err
     &   )

      return
      end function MPI_DCRSNRM1
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MPI_DVECT_WGT_EXPAND_REDUCE
     &  (
     &  V, V_LEN, EXPAND, WEIGHT, DSEND_BUF, DRECV_BUF, BUF_LEN, OP, 
     &  RANK, err 
     &  )
      implicit none 
      double precision, dimension(:), intent(in)      :: V
      integer, intent(in)                             :: V_LEN
      integer, dimension(:), intent(inout)            :: EXPAND
      integer, dimension(:), intent(inout)            :: WEIGHT
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF
      integer, intent(in)                             :: BUF_LEN
      integer                                         :: OP
      integer                                         :: RANK
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i 
      
! CORPS DE LA FONCTION
! INITIALISATION DU BUFFER A ZERO
      call DZEROS(BUF_LEN, DSEND_BUF)
!       write(*,*) size(EXPAND), V_Len
!       write(*,*) size(DSEND_BUF), size(DRECV_BUF), BUF_LEN

! REMPLISSAGE DU BUFFER
      do i = 1, V_LEN
         DSEND_BUF(EXPAND(i)) = V(i)/(WEIGHT(i)*1.0d0)
      enddo
      
! REDUCTION SELON  
      call MPI_REDUCE
     &     (
     &     DSEND_BUF, DRECV_BUF, BUF_LEN, MPI_DOUBLE, OP, RANK, 
     &     MPI_COMM_WORLD, err
     &     )
     
      return 
      end subroutine MPI_DVECT_WGT_EXPAND_REDUCE   
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MPI_DVECT_EXPAND_REDUCE
     &  (
     &  V, V_LEN, EXPAND, DSEND_BUF, DRECV_BUF, BUF_LEN, OP, RANK, err 
     &  )
      implicit none 
      double precision, dimension(:), intent(in)      :: V
      integer, intent(in)                             :: V_LEN
      integer, dimension(:), intent(inout)            :: EXPAND
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF
      integer, intent(in)                             :: BUF_LEN
      integer                                         :: OP
      integer                                         :: RANK
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i 
      
! CORPS DE LA FONCTION
! INITIALISATION DU BUFFER A ZERO
      call DZEROS(BUF_LEN, DSEND_BUF)

! REMPLISSAGE DU BUFFER
      do i = 1, V_LEN
         DSEND_BUF(EXPAND(i)) = V(i)
      enddo
      
! REDUCTION SELON  
      call MPI_REDUCE
     &     (
     &     DSEND_BUF, DRECV_BUF, BUF_LEN, MPI_DOUBLE, OP, RANK, 
     &     MPI_COMM_WORLD, err
     &     )
     
      return 
      end subroutine MPI_DVECT_EXPAND_REDUCE 
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MPI_IVECT_EXPAND_REDUCE
     &  (
     &  V, V_LEN, EXPAND, ISEND_BUF, IRECV_BUF, BUF_LEN, OP, RANK, err 
     &  )
      implicit none 
      integer, dimension(:), intent(in)               :: V
      integer, intent(in)                             :: V_LEN
      integer, dimension(:), intent(inout)            :: EXPAND
      integer, dimension(:), intent(inout)            :: ISEND_BUF
      integer, dimension(:), intent(inout)            :: IRECV_BUF
      integer, intent(in)                             :: BUF_LEN
      integer                                         :: OP
      integer                                         :: RANK
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i 
      
! CORPS DE LA FONCTION
! INITIALISATION DU BUFFER A ZERO
      call IZEROS(BUF_LEN, ISEND_BUF)

! REMPLISSAGE DU BUFFER
      do i = 1, V_LEN
         ISEND_BUF(EXPAND(i)) = V(i)
      enddo
      
! REDUCTION SELON  
      call MPI_REDUCE
     &     (
     &     ISEND_BUF, IRECV_BUF, BUF_LEN, MPI_INT, OP, RANK, 
     &     MPI_COMM_WORLD, err
     &     )
     
      return 
      end subroutine MPI_IVECT_EXPAND_REDUCE     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MPI_DVECT_SYNCH
     &  (
     &  V, V_LEN, SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF, OP, err 
     &  )
      implicit none 
      double precision, dimension(:), intent(inout)   :: V
      integer, intent(in)                             :: V_LEN
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF
      integer                                         :: OP
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i 
      integer                                         :: idum
      
! CORPS DE LA FONCTION
! INITIALISATION DU BUFFER A ZERO
      call DZEROS(NB_SHARE, DSEND_BUF)


      do i = 1, V_LEN
         idum = abs(SHARE_PART(i))
         if(idum > 0) DSEND_BUF(idum) = V(i)
      enddo         
      
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, OP, 
     &   MPI_COMM_WORLD, err
     &   )
     
      do i = 1, V_LEN
         idum = abs(SHARE_PART(i))
         if(idum > 0) V(i) = DRECV_BUF(idum)
      enddo
     
      return 
      end subroutine MPI_DVECT_SYNCH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MPI_DVECT_WGT_SYNCH
     &  (
     &  V, V_LEN, WEIGHT, SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF, 
     &  OP, err 
     &  )
      implicit none 
      double precision, dimension(:), intent(inout)      :: V
      integer, intent(in)                             :: V_LEN
      integer, dimension(:), intent(inout)            :: WEIGHT
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF
      integer                                         :: OP
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i 
      integer                                         :: idum
      
! CORPS DE LA FONCTION
! INITIALISATION DU BUFFER A ZERO
      call DZEROS(NB_SHARE, DSEND_BUF)


      do i = 1, V_LEN
         idum = abs(SHARE_PART(i))
         if(idum > 0) DSEND_BUF(idum) = V(i)/WEIGHT(i)
      enddo         
      
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, OP, 
     &   MPI_COMM_WORLD, err
     &   )
     
      do i = 1, V_LEN
         idum = abs(SHARE_PART(i))
         if(idum > 0) V(i) = DRECV_BUF(idum)
      enddo
     
      return 
      end subroutine MPI_DVECT_WGT_SYNCH 
!======================================================================!
!                                                                      !
!======================================================================!
      end module MPI_BlasAddonsMod