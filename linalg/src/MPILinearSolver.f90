#include "../../rules.inc"
      module MPI_LinearSolverMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use MPI_BlasAddonsMod
      use MPI_KrylovMethodMod
    
      use MatrixMod

      implicit none 

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
! DEBUT DE L'AIGUILLAGE                                                !
!======================================================================!
      subroutine MPI_LinSolve
     &  (
     &  A, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &  Maxfil, solver, WEIGHT, SHARE_PART, NB_SHARE, EXPAND, RESTRICT,
     &  err 
     &  )
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                        :: A
      double precision, dimension(:), intent(inout)      :: x
      double precision, dimension(:), intent(inout)      :: b
      double precision, intent(in)                       :: aTol
      double precision, intent(in)                       :: maxTol
      logical, intent(in)                                :: LPrecond
      character(len=*), intent(in)                       :: LPtype
      logical, intent(in)                                :: RPrecond
      character(len=*), intent(in)                       :: RPtype
      integer, intent(in)                                :: Maxfil
      character(len=*), intent(in)                       :: solver
      integer, dimension(:), intent(inout), pointer      :: WEIGHT
      integer, dimension(:), intent(inout), pointer      :: SHARE_PART
      integer, intent(in)                                :: NB_SHARE
      integer, dimension(:), intent(inout), pointer      :: EXPAND
      integer, dimension(:), intent(inout), pointer      :: RESTRICT
      integer, intent(out)                               :: err

! LANCEMENT DU SOLVEUR LINEAIRE PARALELLE
      call MPI_KrylovSolve
     &   (
     &   A, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &   Maxfil, solver, WEIGHT, SHARE_PART, NB_SHARE, EXPAND, 
     &   RESTRICT, err 
     &   )

      return
      end subroutine MPI_LinSolve
!======================================================================!
!                                                                      !
!======================================================================!


!--------------- DRIVERS POUR LES SOLVEURS ITERATIFS ------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MPI_KrylovSolve
     &  (
     &   A, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &   Maxfil, method, WEIGHT, SHARE_PART, NB_SHARE, EXPAND, 
     &   RESTRICT, err 
     &  )
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      double precision, intent(in)                    :: aTol
      double precision, intent(in)                    :: maxTol
      logical, intent(in)                             :: LPrecond
      character(len=*), intent(in)                    :: LPtype
      logical, intent(in)                             :: RPrecond
      character(len=*), intent(in)                    :: RPtype
      integer, intent(in)                             :: Maxfil
      character(len=*), intent(in)                    :: method
      integer, dimension(:), intent(inout), pointer   :: WEIGHT
      integer, dimension(:), intent(inout), pointer   :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      integer, dimension(:), intent(inout), pointer   :: EXPAND
      integer, dimension(:), intent(inout), pointer   :: RESTRICT
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: AVal         =>NULL()
      integer, dimension(:), pointer            :: ACol         =>NULL()
      integer, dimension(:), pointer            :: ARow         =>NULL()
      integer                                   :: ADim
      type(MPI_IterMethData)                    :: IMD
      integer                                   :: i
      integer                                   :: idum
      double precision, dimension(:), pointer   :: LS          => NULL()
      double precision, dimension(:), pointer   :: RS          => NULL()
      double precision                          :: nrminf      = 0.0d0
      double precision                          :: tol         = 0.0d0
      logical                                   :: ldum        = .false.
      
! COMMUNICATIONS
      double precision,dimension(:),pointer     :: DSEND_BUF =>NULL()    
      double precision,dimension(:),pointer     :: DRECV_BUF =>NULL()

! HERE WE GO!
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
      if(.not. isMatStorage(A,'CRS'))then
         call matConvert(A,'CRS', err)
         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'KrylovSolve')
            return
         endif 
      endif 

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
      call getMatTbl(A, ARow, ACol, AVal, err)
      ADim = getRowDim(A)
      
! ALLOCATION 
      allocate(LS(ADim), stat=err)
      if(err==0) allocate(RS(ADim), stat=err)
      if(err==0) allocate(DSEND_BUF(NB_SHARE), stat=err)
      if(err==0) allocate(DRECV_BUF(NB_SHARE), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DirectSolve')
         return
      endif
         
! REMISE A L'ECHELLE
      call ComputeRescale(A, LS, RS, err)
      call SyncRescaleFactor
     &   (
     &   ADim, LS, RS, WEIGHT, SHARE_PART, NB_SHARE, DSEND_BUF, 
     &   DRECV_BUF, err
     &   )         
      call Rescale(A, LS, RS, err)
      call DXDIVY(ADim,b,LS)
         
      nrminf = MPI_DNRMINF(ADim,b)
      tol = 0.5d0*epsilon(1.0d0)
      
      if(nrminf <= tol)then 
         nrminf = 1.0d0
      else
         call DSCAL(ADim, 1.0d0/nrminf, b, 1)
!          do i = 1, ADim
!             if(abs(b(i))<=tol) b(i) = 0.0d0
!          enddo
      endif

! INITIALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call MPI_IterMethInitialize
     &  (
     &   IMD, ADim, AVal, ARow, ACol, aTol, maxTol, LPrecond, LPType, 
     &   RPrecond, RPType, Maxfil, WEIGHT, SHARE_PART, NB_SHARE, 
     &   EXPAND, RESTRICT, err 
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif 

! EVALUATION D'UNE SOLUTION INITIALE
      call DZEROS(ADim, x)

! RESOLUTION
      call MPI_IterMethSolve
     &  (
     &  IMD, ADim, AVal, ARow, ACol, x, b, method, err
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif 

! FINALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call  MPI_IterMethFinalize(IMD, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif
      
! REMISE A L'ECHELLE
!       if(.not.(ldum .or. LPrecond .or. RPrecond)) 
      call DSCAL(ADim, nrminf, x, 1)
      call DXDIVY(ADim,x,RS)
      call Unrescale(A, LS, RS, err)
      
! DESALLOCATION
      deallocate(LS)
      deallocate(RS)
      deallocate(DSEND_BUF)
      deallocate(DRECV_BUF)
      
      nullify(LS)
      nullify(RS)
      nullify(DSEND_BUF)
      nullify(DRECV_BUF)

      err = OK()
      return 
      end subroutine MPI_KrylovSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SyncRescaleFactor
     &   (
     &   ADim, LS, RS, WEIGHT, SHARE_PART, NB_SHARE, DSEND_BUF, 
     &   DRECV_BUF, err
     &   )
      implicit none
! ARGUMENTS
      integer, intent(in)                             :: ADim
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, dimension(:), intent(inout)            :: WEIGHT
      integer, dimension(:), intent(inout)            :: SHARE_PART
      integer, intent(in)                             :: NB_SHARE
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF
      integer, intent(out)                            :: err
      
! VARIABLE 
      integer                                   :: i 
      integer                                   :: idum
      
! CORPS DE LA ROUTINE
! COMMUNICATION DE LS
      call DZEROS(NB_SHARE,DSEND_BUF)
      do i = 1, ADim
         idum = abs(SHARE_PART(i))
         if(idum > 0) DSEND_BUF(idum) = LS(i)
      enddo

      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, MPI_MAX, 
     &   MPI_COMM_WORLD, err
     &   )
     
! CORRECTION DE LS
      do i = 1, ADim
         idum = ABS(SHARE_PART(i))
         if(idum > 0) LS(i) = DRECV_BUF(idum)
      enddo      
      
! COMMUNICATION RS
      call DZEROS(NB_SHARE,DSEND_BUF)
      do i = 1, ADim
         idum = abs(SHARE_PART(i))
         if(idum > 0) DSEND_BUF(idum) = RS(i)
      enddo

      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, NB_SHARE, MPI_DOUBLE, MPI_MAX, 
     &   MPI_COMM_WORLD, err
     &   )
     
! CORRECTION DE RS 
      do i = 1, ADim
         idum = ABS(SHARE_PART(i))
         if(idum > 0) RS(i) = DRECV_BUF(idum)
      enddo    
      
      err = OK()
      return 
      end subroutine SyncRescaleFactor
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirectSolve(A,x,b,solver, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      character(len=*)                                :: solver
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: AVal         =>NULL()
      integer, dimension(:), pointer            :: ACol         =>NULL()
      integer, dimension(:), pointer            :: ARow         =>NULL()
      integer                                   :: ARowDim
      integer                                   :: AColDim
      integer                                   :: i 
      double precision, dimension(:), pointer   :: LS          => NULL()
      double precision, dimension(:), pointer   :: RS          => NULL()
      double precision                          :: nrminf      =  0.0d0
      double precision                          :: tol

! HERE WE GO!
      select case(trim(solver))
#ifdef PARDISO_
      case('PDS')
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
         if(.not. isMatStorage(A,'CRS'))then
            call matConvert(A,'CRS', err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, 'DirectSolve')
               return
            endif 
         endif 

! REINITIALISATION DES POINTEURS
         nullify(ACol)
         nullify(ARow)
         nullify(AVal)

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
         call getMatTbl(A, ARow, ACol, AVal, err)
         ARowDim = getRowDim(A)

! ALLOCATION 
         allocate(LS(ARowDim), stat=err)
         if(err==0) allocate(RS(ARowDim), stat=err)
         if(err /= 0)then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'DirectSolve')
            return
         endif
         
! REMISE A L'ECHELLE
         call ComputeRescale(A, LS, RS, err)
         call Rescale(A, LS, RS, err)
         call DXDIVY(ARowDim,b,LS)
         
         nrminf = DNRMINF(ARowDim,b)
         tol    = 0.5d0*epsilon(1.0d0)
      
         if(nrminf <= tol)then 
            nrminf = 1.0d0
         else
            call DSCAL(ARowDim, 1.0d0/nrminf, b, 1)
            do i = 1, ARowDim
               if(abs(b(i))<=tol) b(i) = 0.0d0
            enddo
         endif
         
! APPEL DU SOLVEUR
         call PardisoSolve(ARowDim, AVal, ARow, ACol, x, b, err)

         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'DirectSolve')
         else
            err = OK()
         endif 
         
! REMISE A L'ECHELLE
         call DSCAL(ARowDim, nrminf, x, 1)
         call DXDIVY(ARowDim,x,RS)   
         call Unrescale(A, LS, RS, err)
   
! DESALLOCATION
         deallocate(LS)
         deallocate(RS)
         nullify(LS)
         nullify(RS)
#endif
      
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DirectSolve')
      end select
      
      

      return 
      end subroutine DirectSolve
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef PARDISO_MKL_
      subroutine PardisoSolve
     &  (
     &   ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), intent(in)               :: ARowPtr
      integer, dimension(:), intent(in)               :: AColInd
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: nrhs        = 0
      integer                                   :: maxfct      = 0
      integer                                   :: mnum        = 0
      integer                                   :: mtype       = 0
      integer                                   :: phase       = 0
      integer                                   :: msglvl      = 0
      integer                                   :: idum        = 0

      integer, dimension(64)                    :: iparm       = 0
      integer*8, dimension(64)                  :: pt          = 0

      double precision                          :: ddum        = 0.0d0

! INITIALISATION
      mtype     = 11 ! MATRICE REEl NON-SYMETRIQUE
      call pardisoinit(pt, mtype, iparm)

      msglvl    = 0 
      nrhs      = 1
      maxfct    = 1 
      mnum      = 1

! RESOLUTION DU SYSTEME Mx = b
      phase     = 13  
      iparm(8)  = 1 
      iparm(60) = 0

      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, b, x, err
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 

! LIBERATION DE LA MEMOIRE INTERNE DE PARDISO
      phase     = -1
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, ddum, idum, idum,
     &   idum, nrhs, iparm, msglvl, ddum, ddum, err
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve2')
      else
         err = OK()
      endif 

      return
      end subroutine PardisoSolve
#endif
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef PARDISO_PRJ_
      subroutine PardisoSolve
     &  (
     &   ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), intent(in)               :: ARowPtr
      integer, dimension(:), intent(in)               :: AColInd
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: nrhs        = 0
      integer                                   :: maxfct      = 0
      integer                                   :: mnum        = 0
      integer                                   :: mtype       = 0
      integer                                   :: phase       = 0
      integer                                   :: msglvl      = 0
      integer                                   :: idum        = 0

      integer, dimension(64)                    :: iparm       = 0
      double precision, dimension(64)           :: dparm       = 0.0d0
      integer*8, dimension(64)                  :: pt          = 0

      double precision                          :: ddum        = 0.0d0

! INITIALISATION
      mtype     = 11 ! MATRICE REEl NON-SYMETRIQUE
      call pardisoinit(pt, mtype, 0, iparm, dparm, err)

      iparm(3)  = 1
      msglvl    = 0 
      nrhs      = 1
      maxfct    = 1 
      mnum      = 1

! RESOLUTION DU SYSTEME Mx = b
      phase     = 13  
      iparm(8)  = 1 
      iparm(60) = 0

      
      phase     = 11 
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )
     
      phase     = 22
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )
     
      phase     = 33
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, b, x, err, dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 

! LIBERATION DE LA MEMOIRE INTERNE DE PARDISO
      phase     = -1
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, ddum, idum, idum,
     &   idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve2')
      else
         err = OK()
      endif 

      return
      end subroutine PardisoSolve
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      end module MPI_LinearSolverMod
