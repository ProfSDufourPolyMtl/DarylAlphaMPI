#include "../../rules.inc"   

#undef PARDISO_DEF_  

#ifdef PARDISO_PRJ_
#define PARDISO_DEF_
#endif

      module MPI_PreconditionerMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use BlasAddonsMod
      use MatrixMod
      use MPI_BlasAddonsMod
      use MPI

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURE                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURE DE DONNEES                                                !
!======================================================================!
! PRECONDITIONNEUR AU FORMAT CRS
      type MPI_Preconditioner
      private
         character(len=8)                       :: PType       = ''
         integer                                :: Pdim        = 0
         integer, dimension(:), pointer         :: Ptr         =>NULL()
         integer, dimension(:), pointer         :: DiagPtr     =>NULL()
         integer, dimension(:), pointer         :: Ind         =>NULL()
         double precision, dimension(:), pointer:: Val         =>NULL()
         double precision, dimension(:), pointer:: AVal        =>NULL()
         
! POUR ILUT
         integer                                :: MAXFIL      = 0
         
! POUR SCHWARZ
!          character(len=4)                       :: LUSOLVER    = ''
         
! POUR UMFPACK
         integer*8                              :: numeric     = 0
         integer*8                              :: symbolic    = 0
         integer*8                              :: sys         = 0
         double precision, dimension(20)        :: control     = 0.0d0
         double precision, dimension(90)        :: info        = 0.0d0

! POUR PARDISO
         integer                                :: nrhs        = 0
         integer                                :: maxfct      = 0
         integer                                :: mnum        = 0
         integer                                :: mtype       = 0
         integer                                :: phase       = 0
         integer                                :: msglvl      = 0         
         integer, dimension(64)                 :: iparm       = 0
         double precision, dimension(64)        :: dparm       = 0.0d0
         integer*8, dimension(64)               :: pt          = 0

! VECTEUR TEMPORAIRE POUR L'APPLICATION DU PRECONDITIONNEUR
         double precision, dimension(:), pointer:: dTmp        =>NULL() 
         double precision, dimension(:), pointer:: r            =>NULL() 
         double precision, dimension(:), pointer:: s            =>NULL()
         double precision, dimension(:), pointer:: t            =>NULL()
         double precision, dimension(:), pointer:: u            =>NULL()

! COMMUNICATIONS
         integer, dimension(:), pointer            :: WEIGHT    =>NULL()
         integer, dimension(:), pointer            :: SHARE_PART=>NULL()
         integer                                   :: NB_SHARE
         
         integer, dimension(:), pointer            :: EXPAND    =>NULL()
         integer, dimension(:), pointer            :: RESTRICT  =>NULL()
         
         double precision,dimension(:),pointer     :: DSEND_BUF =>NULL()    
         double precision,dimension(:),pointer     :: DRECV_BUF =>NULL()

! VARIABLE POUR LE CONTROLE DE L'INITIALISATION
         logical                                :: INITIALIZED  =.false.
      end type MPI_Preconditioner

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: newILUO
      private                                   :: ILUOVect
      private                                   :: delILUO
      
      private                                   :: ILUSolve
      private                                   :: ILUTSolve
      
      private                                   :: newMILUP
      private                                   :: MILUPVect
      private                                   :: delMILUP  
      
#ifdef PARDISO_DEF_      
      private                                   :: newSchwarz
      private                                   :: SchwarzVect
      private                                   :: delSchwarz  
      
      private                                   :: newPDSSchwarz
      private                                   :: PDSSchwarzTSolve
      private                                   :: PDSSchwarzSolve
      private                                   :: delPDSSchwarz
#endif
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  MPI_newPrecond
     &  (
     &  P, PType, Maxfil, ADim, AVal, APtr, AInd, WEIGHT, SHARE_PART, 
     &  NB_SHARE, EXPAND, RESTRICT, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)              :: P
      character(len=*), intent(in)                         :: PType
      integer, intent(in)                                  :: Maxfil
      integer, intent(in)                                  :: ADim
      double precision, dimension(:), pointer, intent(in)  :: AVal
      integer, dimension(:), pointer, intent(in)           :: APtr
      integer, dimension(:), pointer, intent(in)           :: AInd
      integer, dimension(:), pointer, intent(inout)        :: WEIGHT
      integer, dimension(:), pointer, intent(inout)        :: SHARE_PART
      integer, intent(in)                                  :: NB_SHARE
      integer, dimension(:), pointer, intent(inout)        :: EXPAND
      integer, dimension(:), pointer, intent(inout)        :: RESTRICT
      integer, intent(out)                                 :: err

! VERIFICATION(S)
      if(P%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'newPrecond')
         return
      endif 

      if(ADim <= 0)then
         err = EMPTY_ERR()
         call WriteErrMessage(err, 'newPrecond')
         return
      endif 
      
! CONNECTIONS ET ALLOCATION
      P%WEIGHT     => WEIGHT
      P%SHARE_PART => SHARE_PART
      P%NB_SHARE   =  NB_SHARE
      
      P%EXPAND     => EXPAND
      P%RESTRICT   => RESTRICT
      
      allocate(P%DSEND_BUF(P%NB_SHARE),stat=err)
      if(err==0) allocate(P%DRECV_BUF(P%NB_SHARE),stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MPI_IterMethInitialize')
         return
      endif

! CHOIX DU SOLVEUR DIRECT A LA COMPILATION         
! #ifdef PARDISO_DEF_
!          P%LUSOLVER = 'PDS'
! #endif   

! INITIALISATION DU PRECONDITIONNEUR 
      P%PType  = trim(PType)
      P%MAXFIL = Maxfil

      select case(trim(PType))
      case('ILUO')
        call newILUO(P, ADim, AVal, APtr, AInd, err)

      case('MILUP')
        call newMILUP(P, Maxfil, ADim, AVal, APtr, AInd, err)
        
#ifdef PARDISO_DEF_        
      case('SCHWARZ')
        call newSchwarz(P, ADim, AVal, APtr, AInd, err)
        
      case('SCHWARZN')
        call newSchwarz(P, ADim, AVal, APtr, AInd, err)
        
      case('SCHWARZP')
        call newSchwarz(P, ADim, AVal, APtr, AInd, err)
#endif

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'newPrecond')
         return
      end select

! ALLOCATION DU VECTEUR TEMPORAIRE
      if(err == OK())then
         allocate(P%dTmp(ADim), stat = err)
         if(err == 0) allocate(P%r(ADim), stat = err)
         if(err == 0) allocate(P%s(ADim), stat = err)
         if(err == 0) allocate(P%t(ADim), stat = err)
         if(err == 0) allocate(P%u(ADim), stat = err)
         if(err /= 0) then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'newPrecond')
            return
         endif 
      endif

      P%INITIALIZED  = .true.

      return
      end subroutine MPI_newPrecond
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  MPI_PrecondVect(TN, P, v)
      implicit none 
! ARGUMENT(S)
      character(len=1), intent(in)                          :: TN
      type(MPI_Preconditioner), intent(inout)               :: P
      double precision, dimension(:), intent(inout)         :: v
      
! VARIABLES
      integer                                   :: idum
      integer                                   :: i, j
      double precision                          :: ddum
      double precision                          :: nrmA
      double precision                          :: nrmAt
      double precision                          :: omega 
      character(len=1)                          :: T
      character(len=1)                          :: N
      integer                                   :: err
      double precision :: nrm

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         call WriteErrMessage(FAILURE(), 'PrecondVect')
         stop 
      endif 
      
! AIGUILLAGE VERS LA BONNE FONCTION
      select case(trim(P%PType))
      case('ILUO')
         call ILUOVect(TN, P, v)
         
! COMMUNICATION 
         call MPI_DVECT_WGT_SYNCH
     &   (
     &   V, P%Pdim, P%WEIGHT, P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, 
     &   P%DRECV_BUF, MPI_SUM, err 
     &   )         

      case('MILUP')
         call MILUPVect(TN, P, v)
         
! COMMUNICATION 
         call MPI_DVECT_WGT_SYNCH
     &   (
     &   V, P%Pdim, P%WEIGHT, P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, 
     &   P%DRECV_BUF, MPI_SUM, err 
     &   ) 

#ifdef PARDISO_DEF_     
      case('SCHWARZ')      
         call SchwarzVect(TN, P, v)
         
! COMMUNICATION 
         call MPI_DVECT_WGT_SYNCH
     &   (
     &   V, P%Pdim, P%WEIGHT, P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, 
     &   P%DRECV_BUF, MPI_SUM, err 
     &   ) 

      case('SCHWARZN')
         call DCOPY(P%Pdim, v, 1, P%r, 1)
         call DZEROS(P%Pdim, P%s)
         
         do j = 1, P%MAXFIL
            call SchwarzVect(TN, P, P%r)
! COMMUNICATION 
            call MPI_DVECT_WGT_SYNCH
     &      (
     &      P%r, P%Pdim, P%WEIGHT, P%SHARE_PART, P%NB_SHARE,  
     &      P%DSEND_BUF, P%DRECV_BUF, MPI_SUM, err 
     &      )             
            
            call DAXPY(P%Pdim, 1.0d0, P%r, 1, P%s, 1)
            
            call MPI_DCRSGEMV
     &      (
     &      TN, P%PDim, P%AVal,  P%Ptr, P%Ind, P%s, P%t, 
     &      P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
     &      )   
     
! CALCUL DU RESIDU
            call DCOPY(P%Pdim, v, 1, P%r, 1)
            call DAXPY(P%Pdim, -1.0d0, P%t, 1, P%r, 1)
         enddo
         call DCOPY(P%Pdim, P%s, 1, v,1)
                     
      case('SCHWARZP') 
         T = 'T'
         N = 'N'
         if(trim(TN)=='T')then 
            T = 'N'
            N = 'T'
         endif
      
         call DCOPY(P%Pdim, v, 1, P%u,1)
         
! APPROXIMATION POLYNOMIAL DE L'INVERSE DE AtA
         nrmA  = MPI_DNRMP
     &   (
     &   P%Ptr(P%PDim+1)-1, P%AVal, 2.0d0, P%WEIGHT, P%SHARE_PART  
     &   )         
         omega = 1.0d0/(nrmA*nrmA+1.0d-10)
                  
         call MPI_DCRSGEMV
     &   (
     &   T, P%PDim, P%AVal,  P%Ptr, P%Ind, v, P%r, P%SHARE_PART, 
     &   P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
     &   )
         call DCOPY(P%Pdim, P%r, 1, v,1)
         
<<<<<<< HEAD
! ! CG_NR  
!          call MPI_DCRSGEMV
!      &   (
!      &   TN, P%PDim, P%AVal,  P%Ptr, P%Ind, P%r, P%s, 
!      &   P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
!      &   )
!      
!          do i = 1, P%Pdim
!             P%t(i) = v(i) - P%s(i)
!          enddo
!          
!          call CG_NR
!      &   ( 
!      &   P%PDim, P%AVal,  P%Ptr, P%Ind, P%s, P%t, P%MAXFIL, P%WEIGHT,  
!      &   P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF, err
!      &   )
!      
!          call DAXPY(P%Pdim, 1.0d0, P%s, 1, P%r, 1)
         
! BOUCLE DE SCHWARZ ADDITIVE
         do j = 1, P%MAXFIL*0
! CALCUL DU RESIDU
=======
     
         do j = 1, P%MAXFIL
>>>>>>> 3b677b65cea56861c07f04beac7830c374cd14d1
            call MPI_DCRSGEMV
     &      (
     &      N, P%PDim, P%AVal,  P%Ptr, P%Ind, P%r, P%s, P%SHARE_PART, 
     &      P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
     &      )
     
<<<<<<< HEAD
            do i = 1, P%Pdim
               P%t(i) = v(i) - P%s(i)
            enddo
                                 
! RAFFINEMENT ITERATIF (POINT FIXE)            
            call SchwarzVect(TN, P, P%t)            
            call MPI_DVECT_WGT_SYNCH
=======
            call MPI_DCRSGEMV
>>>>>>> 3b677b65cea56861c07f04beac7830c374cd14d1
     &      (
     &      T, P%PDim, P%AVal,  P%Ptr, P%Ind, P%s, P%t, P%SHARE_PART, 
     &      P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
     &      )
     
            call DAXPY(P%Pdim, -omega, P%t, 1, P%r, 1)
            call DAXPY(P%Pdim, 1.0d0, P%r, 1, v, 1)
         enddo
         call DSCAL(P%Pdim, omega, v, 1)        
                  
! CALCUL DE v - P(AtA)v                
         call MPI_DCRSGEMV
     &   (
     &   TN, P%PDim, P%AVal,  P%Ptr, P%Ind, v, P%s, P%SHARE_PART, 
     &   P%NB_SHARE, P%DSEND_BUF, P%DRECV_BUF
     &   )     
         call DAXPY(P%Pdim, -1.0d0, P%s(i), 1, P%u, 1)

! CORRECTION EN UTILISANT L'INVERSE APPROXIMATIVE DE A (SCHWARZ)
         call SchwarzVect(TN, P, P%u) 
! COMMUNICATION 
         call MPI_DVECT_WGT_SYNCH
     &   (
     &   P%u, P%Pdim, P%WEIGHT, P%SHARE_PART, P%NB_SHARE, P%DSEND_BUF, 
     &   P%DRECV_BUF, MPI_SUM, err 
     &   )      
         call DAXPY(P%Pdim, 1.0d0, P%u, 1, v, 1)
#endif
   
      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'PrecondVect')
      end select
      

      
      return
      end subroutine MPI_PrecondVect
!======================================================================!
!                                                                      !
!======================================================================!
      logical function MPI_isPrecondInitialize(P)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(in)          :: P

! LA REPONSE
      MPI_isPrecondInitialize = P%INITIALIZED
      return
      end function MPI_isPrecondInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  MPI_delPrecond(P, err)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)   :: P
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. P%INITIALIZED) then
         err = OK()
         return
      endif 

! AIGUILLAGE VERS LA BONNE FONCTION DE TERMINAISON
      select case(trim(P%PType))
      case('ILUO')
         call delILUO(P, err)

      case('MILUP')
         call delMILUP(P, err)

#ifdef PARDISO_DEF_         
      case('SCHWARZ')
         call delSchwarz(P, err)
         
      case('SCHWARZN')
         call delSchwarz(P, err)
         
      case('SCHWARZP')
         call delSchwarz(P, err)
#endif

      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'delPrecond')

      end select
 
! DECONNEXION ET DESALLOCATION 
      P%NB_SHARE = 0
      nullify(P%WEIGHT)
      nullify(P%SHARE_PART)
      nullify(P%EXPAND)
      nullify(P%RESTRICT)
      
      if(associated(P%DSEND_BUF)) deallocate(P%DSEND_BUF)
      if(associated(P%DRECV_BUF)) deallocate(P%DRECV_BUF)      
      nullify(P%DSEND_BUF)
      nullify(P%DRECV_BUF)
      
      if(associated(P%dTmp)) deallocate(P%dTmp)
      nullify(P%dTmp)
      
      if(associated(P%r)) deallocate(P%r)
      nullify(P%r)
      
      if(associated(P%s)) deallocate(P%s)
      nullify(P%s)
      
      if(associated(P%t)) deallocate(P%t)
      nullify(P%t)
      
      if(associated(P%u)) deallocate(P%u)
      nullify(P%u)

      if(err == OK())then
         P%INITIALIZED = .false.
      endif 

      return
      end subroutine MPI_delPrecond
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  newILUO
     &  (
     &   P, ADim, AVal, APtr, AInd, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P
      integer, intent(in)                             :: ADim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), pointer, intent(in)      :: APtr
      integer, dimension(:), pointer, intent(in)      :: AInd
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: Pnnz
      integer                                   :: i
      integer                                   :: j
      integer                                   :: jj
      integer                                   :: Pijj
      integer                                   :: k
      integer                                   :: kk
      integer                                   :: Diagkk
      double precision, parameter               :: tol   =  1.0d-20
      double precision, parameter               :: mtol  = -1.0d-20
      double precision, parameter               :: pert  =  1.0d-16

      double precision                          :: Pkk
      double precision                          :: Pik
      double precision                          :: Aij
      integer,allocatable,dimension(:)          :: Pi
      

! INITIALISATION
      P%Ptr => APtr
      P%Ind => AInd
      P%Pdim = ADim
      Pnnz = APtr(ADim+1)-1

! ALLOCATION
      allocate(P%Val(Pnnz), stat = err)
      if(err == 0) allocate(P%DiagPtr(ADim), stat = err)
      if(err == 0) allocate(Pi(ADim), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newILUO')
         return
      endif

! INITIALISATION
      call IZEROS(ADim, Pi)

! CALCUL DU PRECONDITIONNEUR
! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
      do j = APtr(1), APtr(2)-1
         P%Val(j) = AVal(j)
      enddo 

! ELEMENT DIAGONAL 
      P%DiagPtr(1) = 1
      Pkk = P%Val(1)
      if(Pkk >= mtol .and. Pkk <= tol) P%Val(1) = sign(pert,Pkk)


      do i = 2,ADim
! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
         do j = APtr(i), APtr(i+1)-1
            jj  = AInd(j)
            Aij = AVal(j)
            P%Val(j) = Aij
            Pi(jj) = j
         enddo 

! ELEMENT DIAGONAL 
         j = Pi(i)
         P%DiagPtr(i) = j
         Pkk = P%Val(j)
         if(Pkk >= mtol .and. Pkk <= tol) P%Val(j) = sign(pert,Pkk)

! IL N'A PAS D'ELEMENT DIAGONAL
         if(P%DiagPtr(i) == 0) then 
            err = FAILURE()
            deallocate(Pi)
            deallocate(P%DiagPtr)
            deallocate(P%Val)
            nullify(P%DiagPtr)
            nullify(P%Val)
            nullify(P%Ptr)
            nullify(P%Ind)
            call WriteErrMessage(err, 'newILUO')
            return
         endif

! FACTORISATION LU PARTIELLE
         do k = P%Ptr(i), P%DiagPtr(i)-1
            kk     = P%Ind(k)
            Diagkk = P%DiagPtr(kk)
            Pkk    = P%Val(Diagkk)
            if(Pkk >= mtol .and. Pkk <= tol) Pkk = sign(pert,Pkk)
            P%Val(k) = P%Val(k)/Pkk 
            Pik = P%Val(k)
            if(Pik < mtol .or. Pik > tol)then 
               do j = P%DiagPtr(kk)+1, P%Ptr(kk+1)-1
                  jj   = P%Ind(j)
                  Pijj = Pi(jj)
                  if(Pijj /= 0) then 
                     P%Val(Pijj) = P%Val(Pijj) - Pik*P%Val(j)
                  endif
               enddo 
            endif
         enddo 

! REINITIALISATION DE Pi
         Pi(i) = 0
         do j = APtr(i), APtr(i+1)-1
            jj  = AInd(j)
            Pi(jj) = 0
         enddo         
      enddo

! DESALLOCATION DU TABLEAU TEMPORAIRE
      deallocate(Pi)

      err =  OK()
      return
      end subroutine newILUO
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  ILUOVect(TN, P, v)
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(MPI_Preconditioner), intent(inout)         :: P
      double precision, dimension(:), intent(inout)   :: v

! APPLICATION DU PRECONDITIONNEUR
      select case(TN)
      case('T')
! ON APPLIQUE LE PRECONDITIONNEUR TRANSPOSE
! ON RESOUD (LU)^T v = v
         call ILUTSolve(P,v)

      case default
! ON RESOUD LU v = v
         call ILUSolve(P,v)
      end select

      return
      end subroutine ILUOVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delILUO(P, err)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)   :: P
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! LIBERATION DE LA MEMOIRE ET DESASSOCIATION DES POINTEUR
      if(associated(P%Val))then 
         deallocate(P%Val)
         nullify(P%Val)
      endif 

      if(associated(P%DiagPtr))then 
         deallocate(P%DiagPtr)
         nullify(P%DiagPtr)
      endif 
      
      nullify(P%Ptr)
      nullify(P%Ind)
      P%Pdim = 0
      P%PType  = ''

      err = OK()
      return
      end subroutine delILUO
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  newMILUP
     &  (
     &   P, iMaxfil, ADim, AVal, APtr, AInd, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P
      integer, intent(in)                             :: iMaxfil
      integer, intent(in)                             :: ADim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), pointer, intent(in)      :: APtr
      integer, dimension(:), pointer, intent(in)      :: AInd
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: Pnnz
      integer                                   :: i
      integer                                   :: j
      integer                                   :: jj
      integer                                   :: k
      integer                                   :: kk
      integer                                   :: Diagkk
      integer                                   :: LFill
      integer                                   :: UFill  
      integer                                   :: minPi
      integer                                   :: maxPi   
      integer                                   :: FillIn 
      integer                                   :: MAXFIL
      double precision, parameter               :: tol   =  1.0d-20
      double precision, parameter               :: mtol  = -1.0d-20
      double precision, parameter               :: pert  =  1.0d-16

      double precision                          :: Pkk
      double precision                          :: Pik
      integer,allocatable,dimension(:)          :: Pi
      double precision,allocatable,dimension(:) :: LUi
      double precision                          :: NormAi
      double precision                          :: PikTol
      double precision                          :: mPikTol
      

! INITIALISATION
      Maxfil = iMaxfil
      P%Pdim = ADim
      Pnnz = APtr(ADim+1)-1
      Pnnz = Pnnz + 2*Maxfil*ADim !+ Maxfil*(Maxfil+1)
      if(2*Maxfil >= ADim) Pnnz = ADim*ADim ! DANGER D'OVERFOLW

! ALLOCATION (ON EST COURAGEUX...)
      allocate(P%Val(Pnnz), stat = err)
      if(err == 0) allocate(P%Ind(Pnnz), stat = err)
      if(err == 0) allocate(P%Ptr(ADim+1), stat = err)
      if(err == 0) allocate(P%DiagPtr(ADim), stat = err)
      if(err == 0) allocate(Pi(ADim), stat = err)
      if(err == 0) allocate(LUi(ADim), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newMILUP')
         return
      endif

! INITIALISATION
      call IZEROS(ADim, Pi)
      call DZEROS(ADim, LUi)

! CALCUL DU PRECONDITIONNEUR
      FillIn = 0
      Pnnz = 0
      P%Ptr(1) = 1

! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
      do j = APtr(1), APtr(2)-1
         Pnnz           = Pnnz + 1
         P%Ind(Pnnz) = AInd(j)
         P%Val(Pnnz)    = AVal(j)
      enddo  
      P%Ptr(2) = Pnnz + 1

 ! ELEMENT DIAGONAL
      P%DiagPtr(1) = 1
      Pkk = P%Val(1)
      if(Pkk >= mtol .and. Pkk <= tol) P%Val(1) = sign(pert,Pkk)

      MAXFIL = (2*iMAXFIL*ADim)/(2*(ADim - 1))

      do i = 2,ADim         
         NormAi = 0.0d0
! POINTEUR SUR LES ELEMENT DE LA LIGNE i
         do j = APtr(i), APtr(i+1)-1
            jj      = AInd(j)
            Pi(jj)  = j
            LUi(jj) = Aval(j)
            NormAi  = max(NormAi, abs(Aval(j)))
         enddo 
         PikTol  =  NormAi*1.0d-4
         mPikTol = -NormAi*1.0d-4

! IL N'A PAS D'ELEMENT DIAGONAL
         if(Pi(i) == 0) then 
            err = FAILURE()
            deallocate(Pi)
            deallocate(P%DiagPtr)
            deallocate(P%Ptr)
            deallocate(P%Ind)
            deallocate(P%Val)
            nullify(P%DiagPtr)
            nullify(P%Val)
            nullify(P%Ptr)
            nullify(P%Ind)
            call WriteErrMessage(err, 'newMILUP')
            return
         endif

! FACTORISATION LU PARTIELLE
         LFill = 0
         UFill = 0
         j =  APtr(i)
         k =  APtr(i+1)-1
         minPi = AInd(j)
         maxPi = AInd(k)

         do k = APtr(i), Pi(i)-1
            kk     = AInd(k)
            Diagkk = P%DiagPtr(kk)
            Pkk    = P%Val(Diagkk)
            if(Pkk >= mtol .and. Pkk <= tol) Pkk = sign(pert,Pkk)
            LUi(kk) = LUi(kk)/Pkk
            Pik     = LUi(kk)

            if(Pik < mPikTol .or. Pik > PikTol)then 
               do j = P%DiagPtr(kk)+1, P%Ptr(kk+1)-1
                  jj      = P%Ind(j)
                  LUi(jj) = LUi(jj) - Pik*P%Val(j)
                  if(jj > i) UFill = UFill + 1
                  if(jj < i) LFill = LFill + 1
                  if(LUi(jj) >= mtol .and. LUi(jj) <= tol)then 
                     LUi(jj)=0.0d0
                  else
                     if(jj < minPi) minPi = jj 
                     if(jj > maxPi) maxPi = jj
                  endif
               enddo 
            endif
         enddo 

! ON AJOUTE DES ENTREES
         if(LFill < MAXFIL)then 
            UFill = 2*MAXFIL - LFill
         elseif(UFill < MAXFIL)then
            LFill = 2*MAXFIL - UFill
         else
            LFill = MAXFIL
            UFill = MAXFIL
         endif

         do jj = minPi, maxPi
            if(Pi(jj) > 0)then
               Pnnz           = Pnnz + 1
               P%Val(Pnnz)    = LUi(jj)
               P%Ind(Pnnz) = jj

               if(jj == i)then 
                  P%DiagPtr(i) = Pnnz
                  Pkk = P%Val(Pnnz)
                  if(Pkk >= mtol .and. Pkk <= tol)then 
                     P%Val(Pnnz) = sign(pert,Pkk)
                  endif 
               endif
               Pi(jj)  = 0
            elseif(jj < i)then
               if(LFill>0 .and. (LUi(jj)<mtol .or. LUi(jj)>tol))then
                  Pnnz           = Pnnz + 1
                  P%Val(Pnnz)    = LUi(jj)
                  P%Ind(Pnnz) = jj
                  LFill  = LFill - 1
                  FillIn = FillIn + 1
               endif 
            elseif(jj>i)then
               if(UFill>0 .and. (LUi(jj)<mtol .or. LUi(jj)>tol))then
                  Pnnz           = Pnnz + 1
                  P%Val(Pnnz)    = LUi(jj)
                  P%Ind(Pnnz) = jj
                  UFill  = UFill - 1 
                  FillIn = FillIn + 1
               endif
            endif 
            LUi(jj) = 0.0d0
         enddo
         P%Ptr(i+1) = Pnnz + 1

         if(i < ADim) 
     &   MAXFIL = (2*iMAXFIL*ADim - FillIn)/(2*(ADim - i))
         MAXFIL = MAX(0, MAXFIL)
         MAXFIL = MIN((ADim-1)/2, MAXFIL)
      enddo

! DESALLOCATION DU TABLEAU TEMPORAIRE
      deallocate(Pi)
      deallocate(LUi)

      err =  OK()
      return
      end subroutine newMILUP
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  MILUPVect(TN, P, v)
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(MPI_Preconditioner), intent(inout)         :: P
      double precision, dimension(:), intent(inout)   :: v

! APPLICATION DU PRECONDITIONNEUR
      select case(TN)
      case('T')
! ON APPLIQUE LE PRECONDITIONNEUR TRANSPOSE
! ON RESOUD (LU)^T v = v
         call ILUTSolve(P,v)

      case default
! ON RESOUD LU v = v
         call ILUSolve(P,v)
      end select

      return
      end subroutine MILUPVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delMILUP(P, err)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)      :: P
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! LIBERATION DE LA MEMOIRE ET DESASSOCIATION DES POINTEUR
      deallocate(P%DiagPtr)
      deallocate(P%Ptr)
      deallocate(P%Ind)
      deallocate(P%Val)

      nullify(P%DiagPtr)
      nullify(P%Val)
      nullify(P%Ptr)
      nullify(P%Ind)

      P%Pdim = 0
      P%PType  = ''

      err = OK()
      return
      end subroutine delMILUP
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUSolve(P,v)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj
      double precision                                :: tmp

! DESCENTE TRIANGULAIRE Ly = b
      do i = 2, P%Pdim
         do j = P%Ptr(i), P%DiagPtr(i)-1
            jj = P%Ind(j)
            v(i) = v(i) - v(jj)*P%Val(j)
         enddo
      enddo

! MONTEE TRIANGULAIRE Ux = y
      do i = P%Pdim, 1, -1
         j    = P%DiagPtr(i)
         tmp  = 1.0d0/P%Val(j)
         v(i) = v(i)*tmp

         do j = P%DiagPtr(i)+1, P%Ptr(i+1)-1 
            jj = P%Ind(j)
            v(i) = v(i) - v(jj)*P%Val(j)*tmp
         enddo
      enddo 

      return
      end subroutine ILUSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUTSolve(P,v)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj

! DESCENTE TRIANGULAIRE U^Tx = y
      do i = 1, P%Pdim
         j  = P%DiagPtr(i)
         v(i) = v(i)/P%Val(j)

         do j = P%DiagPtr(i)+1, P%Ptr(i+1)-1 
            jj = P%Ind(j)
            v(jj) = v(jj) - v(i)*P%Val(j)
         enddo
      enddo 

! MONTEE TRIANGULAIRE L^Ty = b
      do i = P%Pdim, 2, -1
         do j = P%Ptr(i), P%DiagPtr(i)-1
            jj = P%Ind(j)
            v(jj) = v(jj) - v(i)*P%Val(j)
         enddo
      enddo

      return
      end subroutine ILUTSolve
!======================================================================!
!                                                                      !
!======================================================================!     
#ifdef PARDISO_DEF_
      subroutine newSchwarz(P, ADim, AVal, APtr, AInd, err)
      implicit none 
! ARGUMENTS
      type(MPI_Preconditioner)                              :: P
      integer, intent(in)                                   :: ADim
      double precision, dimension(:), pointer, intent(in)   :: AVal
      integer, dimension(:), pointer, intent(in)            :: AInd
      integer, dimension(:), pointer, intent(in)            :: APtr
      integer, intent(out)                                  :: err
      
! VARIABLES
      integer                                   :: Pnnz
      integer                                   :: rank
      integer                                   :: nbProc
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: k 
      integer                                   :: l 
      integer                                   :: idum
      integer                                   :: counter
      logical                                   :: ldum
      
      integer                                   :: C_NNZ
      double precision, dimension(:), pointer   :: C_VAL       => NULL()
      integer, dimension(:), pointer            :: C_ROW       => NULL()
      integer, dimension(:), pointer            :: C_COL       => NULL()
      integer, dimension(:), pointer            :: NNZ         => NULL()  
      
      double precision, dimension(:), pointer   :: DVAL_BUF    => NULL()
      integer, dimension(:), pointer            :: IROW_BUF    => NULL()
      integer, dimension(:), pointer            :: ICOL_BUF    => NULL()
      integer, dimension(:), pointer            :: OFFSET      => NULL()
      integer                                   :: BUF_LEN
      
! INITIALISATION
      P%AVal => AVal
      P%Ptr  => APtr
      P%Ind  => AInd
      P%Pdim =  ADim      
      Pnnz   =  APtr(ADim+1)-1
      
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nbProc,err)
      
! ALLOCATION 
      allocate(P%Val(Pnnz), stat=err)
      if(err==0) allocate(NNZ(nbProc), stat=err)
      if(err==0) allocate(OFFSET(nbProc), stat=err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newSchwarz')
         return
      endif 
      call DCOPY(Pnnz,AVal,1,P%Val,1)
      

! COMPLETION DU PRECONDITIONNEUR     
      
! ANALYSE DE LA MATRICE
      counter = 0 
      do i = 1, P%Pdim
         do j = P%Ptr(i), P%Ptr(i+1)-1
            idum = P%Ind(j)
            ldum = P%SHARE_PART(i) /= 0
            ldum = ldum .and. P%SHARE_PART(idum) /= 0          
            if(ldum) counter = counter + 1
         enddo
      enddo
      
! COMMUNICATION
      call MPI_ALLGATHER
     &   (
     &   counter, 1, MPI_INT, NNZ, 1, MPI_INT, MPI_COMM_WORLD, err
     &   )  
      
! ALLOCATION DE LA MATRICE DE COMMUNICATION
      C_NNZ     = 0
      OFFSET(1) = 0
      do i = 1, nbProc
         C_NNZ               = C_NNZ       + NNZ(i)
         if(i > 1) OFFSET(i) = OFFSET(i-1) + NNZ(i-1)
      enddo
      BUF_LEN = NNZ(rank+1)
      
      allocate(IROW_BUF(BUF_LEN), stat=err)
      if(err==0) allocate(ICOL_BUF(BUF_LEN), stat=err)
      if(err==0) allocate(DVAL_BUF(BUF_LEN), stat=err)

      if(err==0) allocate(C_ROW(C_NNZ), stat=err)
      if(err==0) allocate(C_COL(C_NNZ), stat=err)
      if(err==0) allocate(C_VAL(C_NNZ), stat=err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newSchwarz')
         return
      endif 
      
! REMPLISSAGE ET COMMUNICATION DE LA MATRICE DES CONTRIBUTIONS
      call IZEROS(BUF_LEN, IROW_BUF)
      call IZEROS(BUF_LEN, ICOL_BUF)
      call DZEROS(BUF_LEN, DVAL_BUF)
      
      counter = 0 
      do i = 1, P%Pdim
         do j = P%Ptr(i), P%Ptr(i+1)-1
            idum = P%Ind(j)
            ldum = P%SHARE_PART(i) /= 0
            ldum = ldum .and. P%SHARE_PART(idum) /= 0          
            if(ldum)then
               counter = counter + 1     
               if(counter > BUF_LEN)then 
                  err = RANGE_ERR()
                  call WriteErrMessage(err, 'newSchwarz', 'remplissage')
                  return
               endif 
               
               IROW_BUF(counter) = P%EXPAND(i)
               ICOL_BUF(counter) = P%EXPAND(idum)
               DVAL_BUF(counter) = P%Val(j)
               P%Val(j)          = 0.0d0
            endif
         enddo
      enddo
      
      call MPI_ALLGATHERV
     &   (
     &   IROW_BUF, BUF_LEN, MPI_INT, C_ROW, NNZ, OFFSET, MPI_INT, 
     &   MPI_COMM_WORLD, err
     &   ) 
     
      call MPI_ALLGATHERV
     &   (
     &   ICOL_BUF, BUF_LEN, MPI_INT, C_COL, NNZ, OFFSET, MPI_INT, 
     &   MPI_COMM_WORLD, err
     &   )
     
      call MPI_ALLGATHERV
     &   (
     &   DVAL_BUF, BUF_LEN, MPI_DOUBLE, C_VAL, NNZ, OFFSET, 
     &   MPI_DOUBLE, MPI_COMM_WORLD, err
     &   )

! COMPLETION DU PRECONDITIONNEUR
      do k = 1, C_NNZ
         i = P%RESTRICT(C_ROW(k))
         j = P%RESTRICT(C_COL(k))
         if(i>0 .and. j>0 .and. i<=P%PDim .and. j<=P%PDim)then
            l = IDICHOSEARCH(j,P%ind,P%Ptr(i),P%Ptr(i+1)-1) 
            if(l > Pnnz)then 
               err = RANGE_ERR()
               call WriteErrMessage(err, 'newSchwarz', 'completion')
               return
            endif
            
            if(l/=0) P%Val(l) = P%Val(l) + C_VAL(k)
            
!             if(i==j) P%Val(l) = P%Val(l) + 1.0d-6
         endif     
      enddo
      
! AIGUILLAGE
      call newPDSSchwarz(P,err)

      
! DESALLOCATION
      deallocate(NNZ)      
      nullify(NNZ)
      
      deallocate(OFFSET)      
      nullify(OFFSET)
      
      deallocate(IROW_BUF)      
      nullify(IROW_BUF)
      
      deallocate(ICOL_BUF)      
      nullify(ICOL_BUF)
      
      deallocate(DVAL_BUF)      
      nullify(DVAL_BUF)
      
      deallocate(C_VAL)      
      nullify(C_VAL)
      
      deallocate(C_ROW)      
      nullify(C_ROW)
      
      deallocate(C_COL)      
      nullify(C_COL)
      
      err = OK()
      return 
      end subroutine newSchwarz      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  SchwarzVect(TN, P, v)
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(MPI_Preconditioner), intent(inout)         :: P
      double precision, dimension(:), intent(inout)   :: v

! APPLICATION DU PRECONDITIONNEUR
      select case(TN)
      case('T')
! ON APPLIQUE LE PRECONDITIONNEUR TRANSPOSE
! ON RESOUD (LU)^T v = v
         call PDSSchwarzTSolve(P,v)     

      case default
! ON RESOUD LU v = v
         call PDSSchwarzSolve(P,v)
         
      end select

      return
      end subroutine SchwarzVect   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delSchwarz(P, err)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)      :: P
      integer, intent(out)                         :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif
      
! AIGUILLAGE
      call delPDSSchwarz(P,err)

! LIBERATION DE LA MEMOIRE ET DESASSOCIATION DES POINTEUR
      if(associated(P%Val)) deallocate(P%Val)
      nullify(P%Val)
      nullify(P%AVal)
      nullify(P%Ptr)
      nullify(P%Ind)

      P%Pdim     = 0
      P%PType    = ''
!       P%LUSOLVER = ''

      err = OK()
      return
      end subroutine delSchwarz              
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newPDSSchwarz(P, err)
      implicit none 
! ARGUMENTS
      type(MPI_Preconditioner), intent(inout)         :: P 
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: idum        = 0
      double precision                          :: ddum        = 0.0d0

! INITIALISATION
!       P%mtype     = 11 ! MATRICE REEl NON-SYMETRIQUE
      P%mtype     = 11
      
      call pardisoinit(P%pt, P%mtype, 0, P%iparm, P%dparm, err)

      P%iparm     = 0
      P%iparm(1)  = 1
      P%iparm(2)  = 2
      P%iparm(3)  = 1
      P%iparm(8)  = 0
      P%iparm(10) = 8
      P%iparm(11) = 1
      P%msglvl    = 0 
      P%nrhs      = 1
      P%maxfct    = 1 
      P%mnum      = 1

! SOLUTION DU SYSTEME Mx = b
            
      P%phase     = 11 
      call pardiso 
     &  (
     &   P%pt, P%maxfct, P%mnum, P%mtype, P%phase, P%PDim, P%Val, 
     &   P%Ptr, P%Ind, idum, P%nrhs, P%iparm, P%msglvl, ddum, ddum, err,
     &   P%dparm
     &  )
     
      P%phase     = 22
      call pardiso 
     &  (
     &   P%pt, P%maxfct, P%mnum, P%mtype, P%phase, P%PDim, P%Val, 
     &   P%Ptr, P%Ind, idum, P%nrhs, P%iparm, P%msglvl, ddum, ddum, err,
     &   P%dparm
     &  )

      err = OK()
      return 
      end subroutine newPDSSchwarz
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine PDSSchwarzSolve (P,v)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P  
      double precision, dimension(:), intent(inout)   :: v
     
! VARIABLES
      integer                                   :: idum        = 0
      double precision                          :: ddum        = 0.0d0
      integer                                   :: err
      integer                                   :: i 
      
      P%iparm(12) = 0 !resolution normale
      P%phase     = 33
      
      call pardiso 
     &  (
     &   P%pt, P%maxfct, P%mnum, P%mtype, P%phase, P%PDim, P%Val, 
     &   P%Ptr, P%Ind, idum, P%nrhs, P%iparm, P%msglvl, v, P%dTmp, err,
     &   P%dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 
      
      do i = 1, P%Pdim
         v(i) = P%dTmp(i)
      enddo
!       call DCOPY(P%Pdim,P%dTmp,1,v,1)
      
      err = OK()
      return 
      end subroutine PDSSchwarzSolve
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine PDSSchwarzTSolve (P,v)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)         :: P  
      double precision, dimension(:), intent(inout)   :: v
     
! VARIABLES
      integer                                   :: idum        = 0
      double precision                          :: ddum        = 0.0d0
      integer                                   :: err
      integer                                   :: i 
   
      P%iparm(12) = 1 !resolution transposee
      P%phase     = 33
      
      call pardiso 
     &  (
     &   P%pt, P%maxfct, P%mnum, P%mtype, P%phase, P%PDim, P%Val, 
     &   P%Ptr, P%Ind, idum, P%nrhs, P%iparm, P%msglvl, v, P%dTmp, err
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 
      
      do i = 1, P%Pdim
         v(i) = P%dTmp(i)
      enddo
      
!       call DCOPY(P%Pdim,P%dTmp,1,v,1)
      
      err = OK()
      return 
      end subroutine PDSSchwarzTSolve     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delPDSSchwarz(P, err)
      implicit none 
! ARGUMENT(S)
      type(MPI_Preconditioner), intent(inout)      :: P
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                   :: idum        = 0 
      double precision                          :: ddum        = 0.0d0
      
! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! LIBERATION DE LA MEMOIRE INTERNE DE PARDISO
      P%phase     = -1
      call pardiso 
     &  (
     &   P%pt, P%maxfct, P%mnum, P%mtype, P%phase, P%PDim, ddum, 
     &   idum, idum, idum, P%nrhs, P%iparm, P%msglvl, ddum, ddum, err,
     &   P%dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve2')
      else
         err = OK()
      endif 

      return
      end subroutine delPDSSchwarz
#endif      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CG_NR
     &  ( 
     &  TN, ADim, AVal, ARow, ACol, x, b, NBITER, WEIGHT, SHARE_PART, 
     &  NB_SHARE, DSEND_BUF, DRECV_BUF, err
     &  )
      implicit none 
! ARGUMENTS
      character(len=1), intent(in)                       :: TN
      integer, intent(in)                                :: ADim
      double precision, dimension(:), pointer, intent(in):: AVal
      integer, dimension(:), pointer, intent(in)         :: ARow
      integer, dimension(:), pointer, intent(in)         :: ACol
      double precision, dimension(:), intent(inout)      :: x
      double precision, dimension(:), intent(in)         :: b
      integer, intent(in)                                :: NBITER
      integer, dimension(:), intent(inout)               :: WEIGHT    
      integer, dimension(:), intent(inout)               :: SHARE_PART
      integer, intent(in)                                :: NB_SHARE
      double precision,dimension(:), intent(inout)       :: DSEND_BUF     
      double precision,dimension(:), intent(inout)       :: DRECV_BUF 
      integer, intent(out)                               :: err

! VARIABLE(S)
      double precision, dimension(:,:), pointer :: rspqdx      =>NULL()
      double precision                          :: rho0        = 0.0d0
      double precision                          :: rho1        = 0.0d0
      double precision                          :: qtq         = 0.0d0
      double precision                          :: alpha       = 0.0d0
      double precision                          :: beta        = 0.0d0
      double precision                          :: nrm2r       = 0.0d0
      double precision                          :: nrminfx     = 0.0d0
      double precision                          :: STOPTOL     = 0.0d0
      double precision                          :: RTOL        = 0.0d0
      
      character(len=1)                          :: N           = ''
      character(len=1)                          :: T           = ''
     
      integer                                   :: k           = 0

! rpw
! r  s  p  q  dx
! 1  2  3  4  5

! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2

! ALLOCATION(S)
      allocate(rspqdx(ADim,5), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CG_NR')
         return
      endif

! INITIALISATION
      nrminfx = MPI_DNRMINF(ADim,x)
      if(nrminfx == 0.0d0) then
      
      N = 'N'
      T = 'T'
      if(trim(TN)=='T')then 
         N = 'T'
         T = 'N'
      endif 
      
! r = b
         call DCOPY(ADim, b, 1, rspqdx(:,1), 1)

      else
! r = -A*x
         call MPI_DCRSGEMV
     &   (
     &    N, ADim, AVal, ARow, ACol, x, rspqdx(:,1),
     &   SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF
     &   )
         call DSCAL(ADim, -1.0d0, rspqdx(:,1), 1)

! r  = b-A*x 
         call DAXPY(ADim, 1.0d0, b(1:ADim), 1, rspqdx(:,1), 1)
      endif

! s = A'*r;
      call MPI_DCRSGEMV
     &   (
     &    T, ADim, AVal, ARow, ACol, rspqdx(:,1), rspqdx(:,2),
     &   SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF
     &   )
     
! rho0 = s'*s;
      rho0  = MPI_DDOT
     &        (
     &        ADim, rspqdx(:,2), rspqdx(:,2), WEIGHT, SHARE_PART
     &        )
      rho1  = rho0;
      
! p = s;
      call DCOPY(ADim, rspqdx(:,2), 1, rspqdx(:,3), 1)
      
! q  = 0.0d0
      call DZEROS(ADim, rspqdx(:,4))

! dx = 0.0d0
      call DZEROS(ADim, rspqdx(:,5))
      
! TOTERANCE DYNAMIQUE
      STOPTOL = 1.0d-6
      nrm2r = SQRT(rho1) + STOPTOL
      k = 0
      
! BOUCLE PRINCIPALE
      do while(k < NBITER .and. nrm2r > STOPTOL)
         k = k + 1

! q = A*p;
         call MPI_DCRSGEMV
     &   (
     &   N, ADim, AVal, ARow, ACol, rspqdx(:,3), rspqdx(:,4),
     &   SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF
     &   )
         
! alpha = rho1/qtq   
         qtq   = MPI_DDOT
     &           (
     &           ADim, rspqdx(:,4), rspqdx(:,4), WEIGHT, 
     &           SHARE_PART
     &           )
         alpha = rho1/qtq
         
! dx = dx + alpha*p;
         call DAXPY(ADim, alpha, rspqdx(:,3), 1, rspqdx(:,5), 1)

! r = r - alpha*q;
         call DAXPY(ADim, -alpha, rspqdx(:,4), 1, rspqdx(:,1), 1)

! s = A'*r;
         call MPI_DCRSGEMV
     &   (
     &   T, ADim, AVal, ARow, ACol, rspqdx(:,1), rspqdx(:,2),
     &   SHARE_PART, NB_SHARE, DSEND_BUF, DRECV_BUF
     &   )
         
         rho0 = rho1
! rho1 = s'*s;
         rho1  = MPI_DDOT
     &           (
     &           ADim, rspqdx(:,2), rspqdx(:,2), WEIGHT, SHARE_PART
     &           )

         beta = rho1/rho0
! p = s + beta*p;
         call DSCAL(ADim, beta, rspqdx(:,3), 1)
         call DAXPY(ADim, 1.0d0, rspqdx(:,2), 1, rspqdx(:,3), 1)

         nrm2r = DSQRT(rho1)
      enddo
      
! x = x + dx 
      call DAXPY(ADim, 1.0d0, rspqdx(:,5), 1, x(1:ADim), 1)
      
! DESALLOCATION
      deallocate(rspqdx)
      nullify(rspqdx)

      err = OK()

      return 
      end subroutine CG_NR    
!======================================================================!
!                                                                      !
!======================================================================!
      end module MPI_PreconditionerMod











