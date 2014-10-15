#include "../../rules.inc"
!======================================================================!
!  Matrix version 2.1                                                  !
!                                                                      !
!  Auteur : Roland Rivard 2008                                         !
!======================================================================!
      module MatrixMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use BlasAddonsMod
      use ErrorMod
      use IOStreamMod
      use ConstantMod
#ifdef HSL_
      use HSL_ZD11_double, Only : ZD11_type
#endif
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
! UN ELEMENT D'UNE MATRICE DYNAMIQUE (C'EST UN FORAMT CCS OU CRS)
      type, private :: dynMatElm
! SECOND INDICE (I.E. INDICE LIGNE OU COLONNE SELON LE FORMAT) 
         integer                                 :: ind  = 0
! LA VALEUR 
         double precision                        :: Val  = 0.0
! POINTEUR SUR L'ELEMENT SUIVANT
         type(dynMatElm), pointer                :: next => NULL()
      end type dynMatElm
!======================================================================!
!                                                                      !
!======================================================================!
! TABLE DE POINTEURS POUR LES MATRICES DYNAMIQUES
      type, private :: prtTbl
         integer                                 :: length  = 0 
         type(dynMatElm), pointer                :: first   => NULL()
      end type prtTbl
!======================================================================!
!                                                                      !
!======================================================================!
! LES MATRICES 
      type Matrix
      private
! FORMAT D'EMMAGASINAGE
         character(len=8)                        :: storage     = ''
! NOMBRE DE COEFFICIENTS NON NULS (STATIQUE)
         integer                                 :: nnz         = 0
! NOMBRE DE COEFFICIENTS NON NULS (DYNAMIQUE)
         integer                                 :: dynNnz      = 0
! DIMENSIONS DE LA MATRICE
         integer                                 :: rowDim      = 0
         integer                                 :: colDim      = 0
! LISTE DES COEFFICIENTS 
         double precision, dimension(:), pointer :: Val        => NULL()
! LISTE DES INDICES LIGNES
         integer, dimension(:), pointer          :: rowInd     => NULL()
! LISTE DES INDICES COLONNES
         integer, dimension(:), pointer          :: colInd     => NULL()
! POINTEUR SUR LE DEBUT DES COLONNES
         integer, dimension(:), pointer          :: colPtr     => NULL()
! POINTEUR SUR LE DEBUT DES LIGNES
         integer, dimension(:), pointer          :: rowPtr     => NULL()
! LES MATRICES DYNAMIQUES
         type(prtTbl), dimension(:), pointer     :: dynMat     => NULL()
! LES MATRICES COMPATIBLES AVEC LES LIB HSL
#ifdef HSL_
         type(ZD11_type), pointer                :: ZD11Mat    => NULL()
#endif
      end type Matrix

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                    :: qsortByCol
      private                                    :: qsortTblCoef
      private                                    :: crsMulVct
      private                                    :: ccsMulVct
      private                                    :: DCCSMULVCT
      private                                    :: DCRSMULVCT
#ifdef HSL_
      private                                    :: ZD11MulVct
#endif
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newMat(M, rowDim, colDim, nnz, storage, err)
      implicit none

! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: nnz
      integer, intent(in)                        :: rowDim, colDim
      character(len=*), intent(in)               :: storage
      integer, intent(out)                       :: err 

! VARIABLES
      integer                                    :: i           = 0 

! VERIFICATION DE LA COHERENCE DES DIMENSIONS
      if (.not. ((rowDim > 0)   .and. 
     &           (colDim > 0)   .and. 
     &           (nnz > 0)))then

        err = LENGTH_ERR()   ! Longuer de table negative ou nulle
        call WriteErrMessage(err, 'newMat')
        return
      endif

! ALLOCATION DE LA MATRICE
      select case(trim(storage))

      case('DCCS')
! ALLOCATION DE MEMOIRE
         allocate(M%dynMat(colDim), stat=err)

         if(err == 0)then
! INITIALISATION 
            do i=1,colDim
               M%dynMat(i)%length = 0
               nullify(M%dynMat(i)%first)
            enddo 
            M%storage  = storage
            M%nnz      = nnz
            M%rowDim   = rowDim
            M%colDim   = colDim
            M%dynNnz   = 0

            err = OK()

         else
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'newMat')
         endif

      case('DCRS')
! REVIENT A EMMAGASINER LA TRANSPOSE DE M AU FORMAT DCCS ET C'EST 
! CE QUI VA CE PASSER

! ALLOCATION DE MEMOIRE
         allocate(M%dynMat(rowDim), stat=err)

         if (err == OK())then
! INITIALISATION 
            do i=1,rowDim
               M%dynMat(i)%length = 0
               nullify(M%dynMat(i)%first)
            enddo 
            M%storage  = storage
            M%nnz   = nnz
            M%rowDim   = colDim
            M%colDim   = rowDim
            M%dynNnz  = 0

            err = OK()

         else
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'newMat')
         endif

      case('CCS')
! ALLOCATION DE MEMOIRE 
         allocate( M%Val(nnz), stat=err )
         if(err==0) allocate( M%rowInd(nnz) , stat=err ) 
         if(err==0) allocate( M%colPtr(colDim + 1) , stat=err )

         if(err == 0)then 
! INITIALISATION 
            M%storage  = storage
            M%nnz   = nnz
            M%rowDim   = rowDim
            M%colDim   = colDim
            M%dynNnz  = 0

            err = OK()

         else
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'newMat')
         endif

      case('CRS')
! ALLOCATION DE MEMOIRE 
         allocate(M%Val(nnz), stat=err)
         if(err==0) allocate(M%colInd(nnz) , stat=err)
         if(err==0) allocate(M%rowPtr(rowDim + 1) , stat=err)

         if(err == 0)then 
! INITIALISATION 
            M%storage  = storage
            M%nnz      = nnz
            M%rowDim   = rowDim
            M%colDim   = colDim
            M%dynNnz   = 0

            err = OK()

         else
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'newMat')
         endif
#ifdef HSL_
      case('ZD11')
! ALLOCATION DE MEMOIRE 
         allocate(M%ZD11Mat, stat=err)
         if(err==0) allocate( M%ZD11Mat%Val(nnz), stat=err )
         if(err==0) allocate( M%ZD11Mat%row(nnz) , stat=err )
         if(err==0) allocate( M%ZD11Mat%col(nnz) , stat=err )
         if(err==0) allocate( M%ZD11Mat%ptr(rowDim + 1) , stat=err )

         if(err == 0)then 
! INITIALISATION 
            M%storage  = storage
            M%nnz      = nnz
            M%rowDim   = rowDim
            M%colDim   = colDim
            M%dynNnz   = 0

            M%ZD11Mat%m  = rowDim
            M%ZD11Mat%n  = colDim
            M%ZD11Mat%ne = nnz

            err = OK()

         else
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'newMat')
         endif
#endif
      case default
         err = INVALID_ARG_ERR() ! Format indetermine
         call WriteErrMessage(err, 'newMat')
      end select

      return
      end subroutine  newMat
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMatStorage(M,storage)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)              :: M
      character(len=*), intent(in)          :: storage

! ASSERTION : LA MATRICE M EST INITIALISEE

! REPONSE
      isMatStorage = (trim(M%storage) == trim(storage))

      return
      end function isMatStorage
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addMat(M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err 
      
! VERIFICATION
      if(ISNAN(val))then 
         err = RANGE_ERR()
         call WriteErrMessage(err,'addMat','NaN')
         return
      endif
     
! ON LANCE LA FONCTION APPROPRIEE
      select case(trim(M%storage))
      case('CRS')
         call addCRSMat(M, rowInd, colInd, Val, err)

      case('CCS')
         call addCCSMat(M, rowInd, colInd, Val, err)

      case('DCCS')
         call addDCCSMat(M, rowInd, colInd, Val, err)

      case('DCRS')
         call addDCRSMat(M, rowInd, colInd, Val, err)
#ifdef HSL_
      case('ZD11')
         call addZD11Mat(M, rowInd, colInd, Val, err)
#endif
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'addMat')
      end select

      return
      end subroutine addMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addCCSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'CCS')then 
          err = INVALID_ARG_ERR() ! Format incorrect
          call WriteErrMessage(err, 'addCCSMat')
          return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addCCSMat','i ou j <=0')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addCCSMat','i ou j > dim')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%colPtr(colInd)
      endInd = M%colPtr(colInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%rowInd(curInd) /= rowInd))

         if( M%rowInd(curInd) < rowInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%rowInd(curInd) == rowInd)then
         M%Val(curInd) = M%Val(curInd) + Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'addCCSMat')
      endif

      return
      end subroutine addCCSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addCRSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'CRS')then 
          err = INVALID_ARG_ERR() ! Format incorrect
          call WriteErrMessage(err, 'addCRSMat')
          return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addCRSMat','i ou j <=0')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addCRSMat','i ou j > dim')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%rowPtr(rowInd)
      endInd = M%rowPtr(rowInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%colInd(curInd) /= colInd))

         if( M%colInd(curInd) < colInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%colInd(curInd) == colInd)then
         M%Val(curInd) = M%Val(curInd) + Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'addCRSMat')
         return
      endif

      return
      end subroutine addCRSMat
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine addZD11Mat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'ZD11')then 
         err = INVALID_ARG_ERR() ! Format incorrect
         call WriteErrMessage(err, 'addZD11Mat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addZD11Mat','i ou j <=0')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addZD11Mat','i ou j > dim')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%ZD11Mat%ptr(rowInd)
      endInd = M%ZD11Mat%ptr(rowInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%ZD11Mat%col(curInd) /= colInd))

         if( M%ZD11Mat%col(curInd) < colInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%ZD11Mat%col(curInd) == colInd)then
          M%ZD11Mat%val(curInd) = M%ZD11Mat%val(curInd) + Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'addZD11Mat')
      endif

      return
      end subroutine addZD11Mat
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addDCCSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      type(dynMatElm), pointer                   :: newElmPtr   =>NULL()
      type(dynMatElm), pointer                   :: current   =>NULL()
      type(dynMatElm), pointer                   :: prvElmPtr   =>NULL()


! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)  

! CONFIRMATION DU FORMAT
      if (trim(M%storage) /= 'DCCS')then 
         err = INVALID_ARG_ERR() ! Mauvais format
         call WriteErrMessage(err, 'addDCCSMat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addDCCSMat','i ou j <=0')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addDCCSMat','i ou j > dim')
         return
      endif 

! PREMIER ELEMENT DANS LA RANGEE
      if(.not. associated(M%dynMat(colInd)%first))then 
! ALLOCATION DE LA MEMOIRE
         allocate(newElmPtr, stat=err)

         if(err /= OK())then 
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'addDCCSMat')
            return
         endif

! INITIALISATION
         newElmPtr%ind = rowInd
         newElmPtr%Val   = Val
         nullify(newElmPtr%next)
         M%dynMat(colInd)%first => newElmPtr
         M%dynNnz = M%dynNnz + 1
         M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1

      else
! RECHERCHE DE DOUBLON, POSITION ET ALLOCATION DE MEMOIRE
         if(rowInd <= M%dynMat(colInd)%first%ind)then

            if(M%dynMat(colInd)%first%ind == rowInd)then
                M%dynMat(colInd)%first%Val = 
     &            M%dynMat(colInd)%first%Val + Val

            else
! ALLOCATION DE LA MEMOIRE
               allocate(newElmPtr, stat=err)
               if(err /= OK())then 
                  err = MEMORY_ERR() ! Memoire insuffisante
                  call WriteErrMessage(err, 'addDCCSMat')
                  return
               endif

! INITIALISATION
               newElmPtr%ind = rowInd
               newElmPtr%Val  = Val
               nullify(newElmPtr%next)
               newElmPtr%next => M%dynMat(colInd)%first
               M%dynMat(colInd)%first => newElmPtr
               M%dynNnz = M%dynNnz + 1
               M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
            endif

         else
            current => M%dynMat(colInd)%first

            do while((rowInd > current%ind) .and.
     &               associated(current%next))
                     prvElmPtr => current
                     current => prvElmPtr%next
            enddo
            
            if(associated(current%next))then

               if(current%ind == rowInd)then
                  current%Val = current%Val + Val

               else
! ALLOCATION DE LA MEMOIRE
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'addDCCSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = rowInd
                  newElmPtr%Val  = Val
                  newElmPtr%next => current
                  prvElmPtr%next => newElmPtr
                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
               endif

            else
                if(current%ind == rowInd)then
                  current%Val = current%Val + Val

                else
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'addDCCSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = rowInd
                  newElmPtr%Val  = Val

                  if(current%ind > rowInd)then
                     newElmPtr%next => current
                     prvElmPtr%next => newElmPtr

                  else
                     nullify(newElmPtr%next)
                     current%next => newElmPtr
                  endif

                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
                endif
            endif
         endif
      endif

      nullify(newElmPtr)
      nullify(prvElmPtr)
      nullify(current)

      err = OK()
      return
      end subroutine addDCCSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addDCRSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      type(dynMatElm), pointer                   :: newElmPtr   =>NULL()
      type(dynMatElm), pointer                   :: current   =>NULL()
      type(dynMatElm), pointer                   :: prvElmPtr   =>NULL()


! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)  

! CONFIRMATION DU FORMAT
      if (trim(M%storage) /= 'DCRS')then 
         err = INVALID_ARG_ERR() ! Mauvais format
         call WriteErrMessage(err, 'addDCRSMat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((colInd <= 0) .or. (rowInd <= 0))then
         write(IOS_STDOUT,'(i0)') colInd
         write(IOS_STDOUT,'(i0)') rowInd
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addDCRSMat','i ou j <=0')
         return
      endif 

      if((colInd > M%colDim) .or. (rowInd > M%rowDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addDCRSMat','i ou j > dim')
         return
      endif 

! PREMIER ELEMENT DANS LA RANGEE
      if(.not. associated(M%dynMat(rowInd)%first))then 
! ALLOCATION DE LA MEMOIRE
         allocate(newElmPtr, stat=err)

         if(err /= OK())then 
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'addDCRSMat')
            return
         endif

! INITIALISATION
         newElmPtr%ind = colInd
         newElmPtr%Val   = Val
         nullify(newElmPtr%next)
         M%dynMat(rowInd)%first => newElmPtr
         M%dynNnz = M%dynNnz + 1
         M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1

      else
! RECHERCHE DE DOUBLON, POSITION ET ALLOCATION DE MEMOIRE
         if(colInd <= M%dynMat(rowInd)%first%ind)then

            if(M%dynMat(rowInd)%first%ind == colInd)then
                M%dynMat(rowInd)%first%Val = 
     &            M%dynMat(rowInd)%first%Val + Val

            else
! ALLOCATION DE LA MEMOIRE
               allocate(newElmPtr, stat=err)
               if(err /= OK())then 
                  err = MEMORY_ERR() ! Memoire insuffisante
                  call WriteErrMessage(err, 'addDCRSMat')
                  return
               endif

! INITIALISATION
               newElmPtr%ind = colInd
               newElmPtr%Val  = Val
               nullify(newElmPtr%next)
               newElmPtr%next => M%dynMat(rowInd)%first
               M%dynMat(rowInd)%first => newElmPtr
               M%dynNnz = M%dynNnz + 1
               M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
            endif

         else
            current => M%dynMat(rowInd)%first

            do while((colInd > current%ind) .and.
     &               associated(current%next))
                     prvElmPtr => current
                     current => prvElmPtr%next
            enddo
            
            if(associated(current%next))then

               if(current%ind == colInd)then
                  current%Val = current%Val + Val

               else
! ALLOCATION DE LA MEMOIRE
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'addDCRSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = colInd
                  newElmPtr%Val  = Val
                  newElmPtr%next => current
                  prvElmPtr%next => newElmPtr
                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
               endif

            else
                if(current%ind == colInd)then
                  current%Val = current%Val + Val

                else
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'addDCRSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = colInd
                  newElmPtr%Val  = Val

                  if(current%ind > colInd)then
                     newElmPtr%next => current
                     prvElmPtr%next => newElmPtr

                  else
                     nullify(newElmPtr%next)
                     current%next => newElmPtr
                  endif

                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
                endif
            endif
         endif
      endif

      nullify(newElmPtr)
      nullify(prvElmPtr)
      nullify(current)

      err = OK()
      return
      end subroutine addDCRSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setMat(M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err 

! ON LANCE LA FONCTION APPROPRIEE
      select case(trim(M%storage))
      case('CRS')
         call setCRSMat(M, rowInd, colInd, Val, err)

      case('CCS')
         call setCCSMat(M, rowInd, colInd, Val, err)

      case('DCCS')
         call setDCCSMat(M, rowInd, colInd, Val, err)

      case('DCRS')
         call setDCRSMat(M, rowInd, colInd, Val, err)
#ifdef HSL_
      case('ZD11')
         call setZD11Mat(M, rowInd, colInd, Val, err)
#endif
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'setMat')
      end select

      return
      end subroutine setMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setCCSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'CCS')then 
          err = INVALID_ARG_ERR() ! Format incorrect
          call WriteErrMessage(err, 'setCCSMat')
          return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setCCSMat')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'setCCSMat')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%colPtr(colInd)
      endInd = M%colPtr(colInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%rowInd(curInd) /= rowInd))

         if( M%rowInd(curInd) < rowInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%rowInd(curInd) == rowInd)then
         M%Val(curInd) = Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'setCCSMat')
      endif

      return
      end subroutine setCCSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setCRSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'CRS')then 
          err = INVALID_ARG_ERR() ! Format incorrect
          call WriteErrMessage(err, 'setCRSMat')
          return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setCRSMat')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'setCRSMat')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%rowPtr(rowInd)
      endInd = M%rowPtr(rowInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%colInd(curInd) /= colInd))

         if( M%colInd(curInd) < colInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%colInd(curInd) == colInd)then
         M%Val(curInd) = Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'setCRSMat')
      endif

      return
      end subroutine setCRSMat
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine setZD11Mat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: curInd      = 0
      integer                                    :: begInd      = 0
      integer                                    :: endInd      = 0
      integer                                    :: incInd      = 0

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)
! ASSERTION : LES INDICES SONT EN BASE 1 ET SONT INITIALISES

! VERIFICATION DU FORMAT DE STOCKAGE
      if(trim(M%storage) /= 'ZD11')then 
         err = INVALID_ARG_ERR() ! Format incorrect
         call WriteErrMessage(err, 'setZD11Mat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setZD11Mat')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'setZD11Mat')
         return
      endif 

! RECHERCHE DICOTOMIQUE
      begInd = M%ZD11Mat%ptr(rowInd)
      endInd = M%ZD11Mat%ptr(rowInd+1)
      incInd = (endInd - begInd)/2
      curInd = begInd + incInd

      do while ( (incInd /= 0) .and. (M%ZD11Mat%col(curInd) /= colInd))

         if( M%ZD11Mat%col(curInd) < colInd)then
             begInd = curInd
         else
             endInd = curInd
         endif

         incInd = (endInd - begInd)/2
         curInd = begInd + incInd
      enddo
      
! AJOUT DU coefICIENT SI POSSIBLE
      if (M%ZD11Mat%col(curInd) == colInd)then
          M%ZD11Mat%val(curInd) = Val
         err = OK()
      else
         err = DOMAIN_ERR() ! Indice inexistante
         call WriteErrMessage(err, 'setZD11Mat')
      endif

      return
      end subroutine setZD11Mat
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setDCCSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      type(dynMatElm), pointer                   :: newElmPtr   =>NULL()
      type(dynMatElm), pointer                   :: current   =>NULL()
      type(dynMatElm), pointer                   :: prvElmPtr   =>NULL()


! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)  

! CONFIRMATION DU FORMAT
      if (trim(M%storage) /= 'DCCS')then 
         err = INVALID_ARG_ERR() ! Mauvais format
         call WriteErrMessage(err, 'setDCCSMat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((rowInd <= 0) .or. (colInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setDCCSMat')
         return
      endif 

      if((rowInd > M%rowDim) .or. (colInd > M%colDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'setDCCSMat')
         return
      endif 

! PREMIER ELEMENT DANS LA RANGEE
      if(.not. associated(M%dynMat(colInd)%first))then 
! ALLOCATION DE LA MEMOIRE
         allocate(newElmPtr, stat=err)

         if(err /= OK())then 
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'setDCCSMat')
            return
         endif

! INITIALISATION
         newElmPtr%ind = rowInd
         newElmPtr%Val = Val
         nullify(newElmPtr%next)
         M%dynMat(colInd)%first => newElmPtr
         M%dynNnz = M%dynNnz + 1
         M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1

      else
! RECHERCHE DE DOUBLON, POSITION ET ALLOCATION DE MEMOIRE
         if(rowInd <= M%dynMat(colInd)%first%ind)then

            if(M%dynMat(colInd)%first%ind == rowInd)then
                M%dynMat(colInd)%first%Val = Val

            else
! ALLOCATION DE LA MEMOIRE
               allocate(newElmPtr, stat=err)
               if(err /= OK())then 
                  err = MEMORY_ERR() ! Memoire insuffisante
                  call WriteErrMessage(err, 'setDCCSMat')
                  return
               endif

! INITIALISATION
               newElmPtr%ind = rowInd
               newElmPtr%Val  = Val
               nullify(newElmPtr%next)
               newElmPtr%next => M%dynMat(colInd)%first
               M%dynMat(colInd)%first => newElmPtr
               M%dynNnz = M%dynNnz + 1
               M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
            endif

         else
            current => M%dynMat(colInd)%first

            do while((rowInd > current%ind) .and.
     &               associated(current%next))
                     prvElmPtr => current
                     current => prvElmPtr%next
            enddo
            
            if(associated(current%next))then

               if(current%ind == rowInd)then
                  current%Val = Val

               else
! ALLOCATION DE LA MEMOIRE
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'setDCCSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = rowInd
                  newElmPtr%Val  = Val
                  newElmPtr%next => current
                  prvElmPtr%next => newElmPtr
                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
               endif

            else
                if(current%ind == rowInd)then
                  current%Val = Val

                else
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'setDCCSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = rowInd
                  newElmPtr%Val = Val

                  if(current%ind > rowInd)then
                     newElmPtr%next => current
                     prvElmPtr%next => newElmPtr

                  else
                     nullify(newElmPtr%next)
                     current%next => newElmPtr
                  endif

                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(colInd)%length = M%dynMat(colInd)%length + 1
                endif
            endif
         endif
      endif

      nullify(newElmPtr)
      nullify(prvElmPtr)
      nullify(current)

      err = OK()
      return
      end subroutine setDCCSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setDCRSMat( M, rowInd, colInd, Val, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: rowInd
      integer, intent(in)                        :: colInd
      double precision, intent(in)               :: Val
      integer, intent(out)                       :: err

! VARIABLES
      type(dynMatElm), pointer                   :: newElmPtr   =>NULL()
      type(dynMatElm), pointer                   :: current   =>NULL()
      type(dynMatElm), pointer                   :: prvElmPtr   =>NULL()      
      
! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)  

! CONFIRMATION DU FORMAT
      if (trim(M%storage) /= 'DCRS')then 
         err = INVALID_ARG_ERR() ! Mauvais format
         call WriteErrMessage(err, 'setDCRSMat')
         return
      endif

! VERIFICATION DE LA VALIDITE DES INDICES
      if((colInd <= 0) .or. (rowInd <= 0))then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setDCRSMat')
         return
      endif 

      if((colInd > M%colDim) .or. (rowInd > M%rowDim))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'setDCRSMat')
         return
      endif 

! PREMIER ELEMENT DANS LA RANGEE
      if(.not. associated(M%dynMat(rowInd)%first))then 
! ALLOCATION DE LA MEMOIRE
         allocate(newElmPtr, stat=err)

         if(err /= OK())then 
            err = MEMORY_ERR() ! Memoire insuffisante
            call WriteErrMessage(err, 'setDCRSMat')
            return
         endif

! INITIALISATION
         newElmPtr%ind = colInd
         newElmPtr%Val = Val
         nullify(newElmPtr%next)
         M%dynMat(rowInd)%first => newElmPtr
         M%dynNnz = M%dynNnz + 1
         M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1

      else
! RECHERCHE DE DOUBLON, POSITION ET ALLOCATION DE MEMOIRE
         if(colInd <= M%dynMat(rowInd)%first%ind)then

            if(M%dynMat(rowInd)%first%ind == colInd)then
                M%dynMat(rowInd)%first%Val = Val

            else
! ALLOCATION DE LA MEMOIRE
               allocate(newElmPtr, stat=err)
               if(err /= OK())then 
                  err = MEMORY_ERR() ! Memoire insuffisante
                  call WriteErrMessage(err, 'setDCRSMat')
                  return
               endif

! INITIALISATION
               newElmPtr%ind = colInd
               newElmPtr%Val  = Val
               nullify(newElmPtr%next)
               newElmPtr%next => M%dynMat(rowInd)%first
               M%dynMat(rowInd)%first => newElmPtr
               M%dynNnz = M%dynNnz + 1
               M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
            endif

         else
            current => M%dynMat(rowInd)%first

            do while((colInd > current%ind) .and.
     &               associated(current%next))
                     prvElmPtr => current
                     current => prvElmPtr%next
            enddo
            
            if(associated(current%next))then

               if(current%ind == colInd)then
                  current%Val = Val

               else
! ALLOCATION DE LA MEMOIRE
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'setDCRSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = colInd
                  newElmPtr%Val  = Val
                  newElmPtr%next => current
                  prvElmPtr%next => newElmPtr
                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
               endif

            else
                if(current%ind == colInd)then
                  current%Val = Val

                else
                  allocate(newElmPtr, stat=err)
                  if(err /= OK())then 
                     err = MEMORY_ERR() ! Memoire insuffisante
                     call WriteErrMessage(err, 'setDCRSMat')
                     return
                  endif

! INITIALISATION
                  newElmPtr%ind = colInd
                  newElmPtr%Val = Val

                  if(current%ind > colInd)then
                     newElmPtr%next => current
                     prvElmPtr%next => newElmPtr

                  else
                     nullify(newElmPtr%next)
                     current%next => newElmPtr
                  endif

                  M%dynNnz = M%dynNnz + 1
                  M%dynMat(rowInd)%length = M%dynMat(rowInd)%length + 1
                endif
            endif
         endif
      endif

      nullify(newElmPtr)
      nullify(prvElmPtr)
      nullify(current)

      err = OK()
      return
      end subroutine setDCRSMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMatTbl(M, rowPtr, colPtr, coefPtr, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                              :: M
      double precision, dimension(:), pointer, intent(inout):: coefPtr
      integer, dimension(:), pointer, intent(inout)         :: rowPtr
      integer, dimension(:), pointer, intent(inout)         :: colPtr
      integer, intent(out)                                  :: err

! ASSERTION : LA MATRICE M EST INITIALISEE ( c'est gerable ... a voir)

! VERIFICATION DE LA VALIDITE DU FORMAT
      if(trim(M%storage) == 'DCCS' .or. trim(M%storage) == 'DCRS')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'getMatTbl')
         return
      endif
      
! CONNECTION DES POINTEURS
      err = EMPTY_ERR()
      
      select case (trim(M%storage))
      case ('CCS')
         if(associated(M%Val) .and.
     &      associated(M%rowInd)  .and.
     &      associated(M%colPtr))then

            coefPtr => M%Val
            rowPtr  => M%rowInd
            colPtr  => M%colPtr

            err = OK()
         endif

      case ('CRS')
         if(associated(M%Val) .and.
     &      associated(M%rowPtr)  .and.
     &      associated(M%colInd))then

            coefPtr => M%Val
            rowPtr  => M%rowPtr
            colPtr  => M%colInd

            err = OK()
         endif
      end select

      if(err /= OK())then
         call WriteErrMessage(err, 'getMatTbl')
      endif

      return
      end subroutine  getMatTbl
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine GetZD11Mat(M, ZD11ptr, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(in)                  :: M
      type(ZD11_type), pointer, intent(inout)   :: ZD11ptr
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(trim(M%storage) /= 'ZD11')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'GetZD11Mat')
         return
      endif 

! PASSAGE DU POINTEUR SUR LA MATRICE DU TYPE ZD11
      ZD11ptr => M%ZD11Mat
      err = OK()

      return
      end subroutine GetZD11Mat
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCCS2CCS (M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: i           = 0
      integer                                    :: j           = 0

      type(dynMatElm), pointer                   :: current   =>NULL()


! VERIFICATION DU FORMAT 
      if(trim(M%storage) /= 'DCCS')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DCCS2CCS')
         return
      endif

! VALIDATION DE LA PRESENCE D'UNE MATRICE DYNAMIQUE
      if((.not. associated(M%dynMat)) .or. (M%dynNnz == 0))then
         err = EMPTY_ERR() ! Matrice inexistante
         call WriteErrMessage(err, 'DCCS2CCS')
         return
      endif

! ALLOCATION DE LA MATRICE AU FORMAT CCS
      allocate(M%Val(M%dynNnz), stat=err)
      if(err==0) allocate(M%rowInd(M%dynNnz), stat=err)
      if(err==0) allocate(M%colPtr(M%colDim + 1), stat=err)

      if(err == 0)then
! CONVERTION ET DESALLOCATION DE LA MATRICE DYNAMIQUE (A REVOIR)
         j = 1
         M%colPtr(1) = 1 
         do i=1,M%colDim
            do while (associated(M%dynMat(i)%first))
               current => M%dynMat(i)%first
               M%rowInd(j)  = current%ind 
               M%Val(j) = current%Val
               M%dynMat(i)%first => current%next
               nullify(current%next)
               deallocate(current)
               j = j + 1
            enddo
            M%colPtr(i+1) =  M%colPtr(i) + M%dynMat(i)%length
         enddo
         M%colPtr(M%colDim+1) = M%dynNnz + 1
         M%nnz = M%dynNnz
         deallocate(M%dynMat)
         nullify(M%dynMat)

         M%storage = 'CCS'
         M%dynNnz = 0

      else 
         err  = MEMORY_ERR() ! Memoire insuffisante
         call WriteErrMessage(err, 'DCCS2CCS')
      endif

      return
      end subroutine DCCS2CCS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCRS2CRS (M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: i           = 0
      integer                                    :: j           = 0

      type(dynMatElm), pointer                   :: current   =>NULL()


! VERIFICATION DU FORMAT 
      if(trim(M%storage) /= 'DCRS')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DCRS2CRS')
         return
      endif

! VALIDATION DE LA PRESENCE D'UNE MATRICE DYNAMIQUE
      if((.not. associated(M%dynMat)) .or. (M%dynNnz == 0))then
         err = EMPTY_ERR() ! Matrice inexistante
         call WriteErrMessage(err, 'DCRS2CRS')
         return
      endif

! ALLOCATION DE LA MATRICE AU FORMAT CRS
      allocate(M%Val(M%dynNnz), stat=err)
      if(err==0) allocate(M%colInd(M%dynNnz), stat=err)
      if(err==0) allocate(M%rowPtr(M%rowDim + 1), stat=err)

      if(err == 0)then
! CONVERTION ET DESALLOCATION DE LA MATRICE DYNAMIQUE (A REVOIR)
         j = 1
         M%rowPtr(1) = 1 
         do i=1,M%rowDim
            do while (associated(M%dynMat(i)%first))
               current => M%dynMat(i)%first
               M%colInd(j)  = current%ind 
               M%Val(j) = current%Val
               M%dynMat(i)%first => current%next
               nullify(current%next)
               deallocate(current)
               j = j + 1
            enddo
            M%rowPtr(i+1) =  M%rowPtr(i) + M%dynMat(i)%length
         enddo
         M%rowPtr(M%rowDim+1) = M%dynNnz + 1
         M%nnz = M%dynNnz
         deallocate(M%dynMat)
         nullify(M%dynMat)

         M%storage = 'CRS'
         M%dynNnz = 0

      else 
         err  = MEMORY_ERR() ! Memoire insuffisante
         call WriteErrMessage(err, 'DCRS2CRS')
      endif

      return
      end subroutine DCRS2CRS
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine DCRS2ZD11 (M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(out)                       :: err

! VARIABLES
      integer                                    :: i           = 0
      integer                                    :: j           = 0
      integer                                    :: itmp        = 0

      type(dynMatElm), pointer                   :: current   =>NULL()


! VERIFICATION DU FORMAT 
      if(trim(M%storage) /= 'DCRS')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DCRS2ZD11')
         return
      endif

! VALIDATION DE LA PRESENCE D'UNE MATRICE DYNAMIQUE
      if((.not. associated(M%dynMat)) .or. (M%dynNnz == 0))then
         err = EMPTY_ERR() ! Matrice inexistante
         call WriteErrMessage(err, 'DCRS2ZD11')
         return
      endif

! ALLOCATION DE LA MATRICE AU FORMAT ZD11
      itmp     = M%colDim
      M%colDim = M%rowDim
      M%rowDim = itmp

      allocate(M%ZD11Mat, stat=err)
      if(err==0) allocate(M%ZD11Mat%val(M%dynNnz), stat=err)
      if(err==0) allocate(M%ZD11Mat%col(M%dynNnz), stat=err)
      if(err==0) allocate(M%ZD11Mat%row(M%dynNnz), stat=err)
      if(err==0) allocate(M%ZD11Mat%ptr(M%rowDim + 1), stat=err)

      if(err == 0)then
! CONVERTION ET DESALLOCATION DE LA MATRICE DYNAMIQUE (A REVOIR)
         j = 1
         M%ZD11Mat%ptr(1) = 1

         do i=1,M%rowDim
            do while (associated(M%dynMat(i)%first))
               current => M%dynMat(i)%first
               M%ZD11Mat%row(j)  = i
               M%ZD11Mat%col(j)  = current%ind 
               M%ZD11Mat%val(j)  = current%Val
               M%dynMat(i)%first => current%next
               nullify(current%next)
               deallocate(current)
               j = j + 1
            enddo
            M%ZD11Mat%ptr(i+1) =  M%ZD11Mat%ptr(i) + M%dynMat(i)%length
         enddo

         M%ZD11Mat%ptr(M%rowDim+1) = M%dynNnz + 1
         M%nnz = M%dynNnz
         M%ZD11Mat%m  = M%rowDim
         M%ZD11Mat%n  = M%rowDim
         M%ZD11Mat%ne = M%nnz
         deallocate(M%dynMat)

         M%storage = 'ZD11'
         M%dynNnz = 0

      else 
         err  = MEMORY_ERR() ! Memoire insuffisante
         call WriteErrMessage(err, 'DCRS2ZD11')
      endif

      return
      end subroutine DCRS2ZD11
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine matConvert(M, storage, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      character(len=*), intent(in)               :: storage
      integer, intent(out)                       :: err 

! CONVERSION 
      select case (trim(M%storage))
      case('DCCS')
         if(trim(storage) == 'CCS')then
            call DCCS2CCS(M, err)
         else
            err = DOMAIN_ERR()
         endif

      case('DCRS')
         if(trim(storage) == 'CRS')then
            call DCRS2CRS(M, err)
#ifdef HSL_
         elseif(trim(storage) == 'ZD11')then
            call DCRS2ZD11(M, err)
#endif
         else
            err = DOMAIN_ERR()
         endif

      case default
         err = INVALID_ARG_ERR()

      end select

      if(err /= OK())then
         call WriteErrMessage(err, 'matConvert')
      endif

      return
      end subroutine matConvert
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine zerosMat(M)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M

! VARIABLES
      integer                                    :: i
      type(dynMatElm), pointer                   :: current   =>NULL()

! ASSERTION : LA MATRICE M EST INITIALISEE

! AIGUILLAGE VERS LA BONNE FONCTION DE REMISE A ZERO DE LA MATRICE M
      select case(trim(M%storage))
      case ('DCCS')
! SI LA MATRICE EST VIDE IL N'Y A RIEN A FAIRE
         if(M%dynNnz == 0) return

         do i=1, M%colDim
            current => M%dynMat(i)%first

            do while (associated(current))
               current%Val = 0.0d0
               current     => current%next
            enddo
         enddo

      case ('DCRS')
! SI LA MATRICE EST VIDE IL N'Y A RIEN A FAIRE
         if(M%dynNnz == 0) return

         do i=1, M%rowDim
            current => M%dynMat(i)%first

            do while (associated(current))
               current%Val = 0.0d0
               current     => current%next
            enddo
         enddo

      case ('CCS')
         call DZEROS(M%nnz, M%Val)

      case ('CRS')
         call DZEROS(M%nnz, M%Val)
#ifdef HSL_
      case ('ZD11')
         call DZEROS(M%nnz, M%ZD11Mat%val)
#endif
      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'zerosMat')
      end select

      return
      end subroutine zerosMat
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getRowDim (M)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)           :: M

! ASSERTION : LA MATRICE M EST INITIALISEE

! AFFECTATION DE ROWDIM.
      getRowDim = M%rowDim
      return
      
      end function getRowDim
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getColDim (M)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)           :: M

! ASSERTION : LA MATRICE M EST INITIALISEE

! AFFECTATION DE COLDIM.
      getColDim = M%colDim
      return
      
      end function getColDim
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNnz (M)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)           :: M

! ASSERTION : LA MATRICE M EST INITIALISEE

! AFFECTATION DE COLDIM.
      getNnz = M%nnz
      return
      
      end function getNnz
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setNnz (M, nnz)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)           :: M
      integer, intent(in)                   :: nnz

! ASSERTION : LA MATRICE M EST INITIALISEE

! AFFECTATION D'UN NOMBRE D'ELEMENTS NON NULS
      M%nnz = nnz
      return
      
      end subroutine setNnz
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getDynNnz (M)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)              :: M

! ASSERTION : LA MATRICE M EST INITIALISEE

! RENVOIE DU NOMBRE D'ELEMENTS NON NULS
      getDynNnz = M%dynNnz
      return
      
      end function getDynNnz
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setDynNnz (M,nnz)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)           :: M
      integer, intent(in)                   :: nnz

! ASSERTION : LA MATRICE M EST INITIALISEE

! AFFECTATION D'UN NOMBRE D'ELEMENTS NON NULS
      M%dynNnz = nnz 
      return
      
      end subroutine setDynNnz
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine matMulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! ON LANCE LA FONCTION APPROPRIEE
      select case(trim(M%storage))
      case('CRS')
         call CRSMulVct(M, v, w, err)

      case('CCS')
         call CCSMulVct(M, v, w, err)

      case('DCCS')
         call DCCSMulVct(M, v, w, err)

      case('DCRS')
         call DCRSMulVct(M, v, w, err)
#ifdef HSL_
      case('ZD11')
         call ZD11MulVct(M, v, w, err)
#endif
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(INVALID_ARG_ERR(), 'matMulVct')
      end select

      return
      end subroutine matMulVct
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine ZD11MulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i            = 0

! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if((size(v) < M%colDim) .or. (size(w) < M%rowDim))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'ZD11MulVct')
         return
      endif 

! CAS DE LA MATRICE 0
      if(M%ZD11Mat%ne == 0)then
         w = 0.0d0
         err = OK()
         return
      endif 

! MULTIPLICATION
      call DZEROS(M%rowDim, w)
      
      do i = 1, M%ZD11Mat%ne
         w(M%ZD11Mat%row(i)) = 
     &   w(M%ZD11Mat%row(i)) +
     &   M%ZD11Mat%val(i)*v(M%ZD11Mat%col(i))
      enddo 

      err = OK()
      return
      end subroutine ZD11MulVct
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCCSMulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i            = 0 
      integer                                   :: j            = 0
      integer                                   :: length       = 0

      type(dynMatElm), pointer                  :: current    =>NULL()

! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if((size(v) < M%colDim) .or. (size(w) < M%rowDim))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'DCCSMulVct')
         return
      endif 

! CAS DE LA MATRICE 0
      if(M%dynNnz == 0)then
         w = 0.0d0
         err = OK()
         return
      endif 

! MULTIPLICATION
      call DZEROS(M%rowDim, w)
      
      do i = 1, M%colDim
         current => M%dynMat(i)%first
         length = M%dynMat(i)%length
!         do while (associated(current))
          do j=1, length
            w(current%ind) = 
     &      w(current%ind) +
     &      current%Val*v(i)

            current => current%next
         enddo 
      enddo

      err = OK()
      return
      end subroutine DCCSMulVct
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCRSMulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i            = 0 
      integer                                   :: j            = 0
      integer                                   :: length       = 0

      type(dynMatElm), pointer                  :: current    =>NULL()

! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if((size(v) < M%colDim) .or. (size(w) < M%rowDim))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'DCRSMulVct')
         return
      endif 

! CAS DE LA MATRICE 0
      if(M%dynNnz == 0)then
         w = 0.0d0
         err = OK()
         return
      endif 

! MULTIPLICATION
      call DZEROS(M%rowDim, w)
      
      do i = 1, M%rowDim
         current => M%dynMat(i)%first
         length = M%dynMat(i)%length
!         do while (associated(current))
          do j=1, length
            w(i) = w(i) + current%Val*v(current%ind)
            current => current%next
         enddo 
      enddo

      err = OK()
      return
      end subroutine DCRSMulVct
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ccsMulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: glbInd       = 0 
      integer                                   :: begInd       = 0
      integer                                   :: i            = 0
      integer                                   :: endInd       = 0

! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if((size(v) < M%colDim) .or. (size(w) < M%rowDim))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'ccsMulVct')
         return
      endif 

! CAS DE LA MATRICE 0
      if(M%nnz == 0)then
         w = 0.0d0
         err = OK()
         return
      endif 

! MULTIPLICATION Mv = w
      call DZEROS(M%rowDim, w)

      do i = 1, M%colDim
         begInd = M%colPtr(i)
         endInd = M%colPtr(i+1) - 1

         do glbInd = begInd, endInd 
            w(M%rowInd(glbInd)) = 
     &      w(M%rowInd(glbInd)) +
     &      M%Val(glbInd)*v(i)
         enddo
      enddo

      err = OK()
      return
      end subroutine ccsMulVct
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine crsMulVct(M, v, w, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(in)                        :: M
      double precision, dimension(:), intent(in)      :: v
      double precision, dimension(:), intent(out)     :: w
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: glbInd       = 0 
      integer                                   :: begInd       = 0
      integer                                   :: i            = 0
      integer                                   :: endInd       = 0


! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if((size(v) < M%colDim) .or. (size(w) < M%rowDim))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'crsMulVct')
         return
      endif 

! CAS DE LA MATRICE 0
      if(M%nnz == 0)then
         w = 0.0d0
         err = OK()
         return
      endif 

! MULTIPLICATION Mv = w
      call DZEROS(M%rowDim, w)

      do i = 1, M%rowDim
         begInd = M%rowPtr(i)
         endInd = M%rowPtr(i+1) - 1

         do glbInd = begInd, endInd 
            w(i) = w(i) + M%Val(glbInd)*v(M%colInd(glbInd))
         enddo
      enddo

      err = OK()
      return
      end subroutine crsMulVct
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine MC60Symmetrize(M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                        :: M
      integer, intent(out)                               :: err

! ON LANCE LA FONCTION APPROPRIEE
      select case(trim(M%storage))
      case('DCCS')
         call DCCS_MC60Symmetrize(M, err)

!       case('DCRS')
! A VENIR
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MC60Symmetrize')
      end select

      err = OK()
      return
      end subroutine MC60Symmetrize
#endif
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine DCCS_MC60Symmetrize(M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: length 
      integer                                   :: ii 
      integer                                   :: jj 
      logical                                   :: noAii
      double precision                          :: val

      type(dynMatElm), pointer                  :: current      =>NULL()
      type(dynMatElm), pointer                  :: toDelete     =>NULL()

! VERIFICATIONS DES DIMENSIONS ET DU FORMAT
      if(trim(M%storage) /= 'DCCS')then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DCCS_MC60Symmetrize')
         return
      endif 

      if(M%colDim /= M%rowDim)then
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'DCCS_MC60Symmetrize')
         return
      endif 

! CALCUL DE LA PARTIE SYMETRIQUE DE LA MATRICE
      do i = 1, M%colDim
         ii = i
         noAii = .true.

         current => M%dynMat(i)%first
         length = M%dynMat(i)%length

          do j = 1, length
            jj  = current%ind
            val = current%Val

            if(ii > jj)then
               call setDCCSMat( M, jj, ii, val, err)
            elseif(ii == jj)then
               noAii = .false.
            endif

            current => current%next
         enddo 

         if(noAii) call setDCCSMat( M, ii, ii, 0.0d0, err)
      enddo

! DESTRUCTION DE LA PARTIE SUPERIEURE
      do i = 1, M%colDim
         do while(i > M%dynMat(i)%first%ind)
            toDelete => M%dynMat(i)%first
            M%dynMat(i)%first => toDelete%next

            nullify(toDelete%next)
            deallocate(toDelete)

            M%dynMat(i)%length = M%dynMat(i)%length - 1
            M%dynNnz = M%dynNnz - 1
         enddo 
      enddo

      err = OK()
      return
      end subroutine DCCS_MC60Symmetrize
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReduceBandwidth(M, ALGO, PERM, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)               :: M
      character(len=*), intent(in)              :: ALGO
      integer, dimension(:), intent(inout)      :: PERM
      integer, intent(out)                      :: err

! AIGUILLAGE   
      select case(trim(ALGO))
#ifdef HSL_
      case('SLOAN')
         call MC60Reordering(M, ALGO, PERM, err)
         if(err /= 0) return
         
      case('RCM')
         call MC60Reordering(M, ALGO, PERM, err)
         if(err /= 0) return
#endif         
      case('METIS')
         call MetisReordering(M, PERM, err)
         if(err /= 0) return
      
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'ReduceBandwidth')
         return
      end select
      
      err = OK()
      return
      end subroutine ReduceBandwidth    
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef HSL_
      subroutine MC60Reordering(M, ALGO, PERM, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)               :: M
      character(len=*), intent(in)              :: ALGO
      integer, dimension(:), intent(inout)      :: PERM
      integer, intent(out)                      :: err

! VARIABLES(S)
      integer                                   :: NNZ
      integer                                   :: N
      integer                                   :: LIRN
      integer                                   :: NSUP
      integer, dimension(:), pointer            :: IRN    => NULL()
      integer, dimension(:), pointer            :: ICPTR  => NULL()
      integer, dimension(:), pointer            :: IW     => NULL()
      integer, dimension(:), pointer            :: VARS   => NULL()
      integer, dimension(:), pointer            :: SVAR   => NULL()
      integer, dimension(:), pointer            :: PERMSV => NULL()
      integer, dimension(:,:), pointer          :: PAIR   => NULL()
      integer, dimension(2)                     :: ICNTL
      integer, dimension(2)                     :: JCNTL
      integer, dimension(4)                     :: INFO

      double precision, dimension(:), pointer   :: W      => NULL()
      double precision, dimension(2)            :: WEIGHT
      double precision, dimension(4)            :: RINFO
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from    = 'MC60Reordering'
      message = ''

! C'EST LOURD, MAIS MOINS A RISQUE ET SURTOUT PLUS SIMPLE A MAINTENIR 
      call MC60Symmetrize(M, err)
      if(err /= 0) then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! CONVERTION DE LA MATRICE EN CCS
! ATTENTION A CE QUI CE PASSE
      NNZ  = getDynNnz(M)
      N    = getColDim(M)

! ICI, JE FORCE LA MATRICE A AVOIR ASSEZ DE PLACE POUR CONTENIR
! LA PARTIE TRIANGULAIRE INFERIEURE ET SUPERIEURE.  C'EST 
! POUR PEMETTRE A MC60 D'AVOIR ASSEZ DE PLACE POUR TRAVAILLER.
      LIRN = 2*NNZ - N
      call setDynNNZ(M,LIRN)


      call MatConvert(M,'CCS',err)
      if(err /= 0) then
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! ICI, JE REPLACE LE NNZ OU IL LE FAUT
      call getMatTbl(M, IRN, ICPTR, W, err)
      ICPTR(N+1) = NNZ + 1


! RENUMEROTATION A L'AIDE DE MC60 (CUTHILL-MCKEE / SLOAN)
      allocate(IW(3*N+1), stat=err)
      if(err ==0) allocate(PAIR(2,N/2), stat=err)
      if(err ==0) allocate(VARS(N), stat=err)
      if(err ==0) allocate(SVAR(N), stat=err)
      if(err ==0) allocate(PERMSV(N), stat=err)

      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from)
         return
      endif

! PARAMETRES
      ICNTL(1) = 0
      ICNTL(2) = 0

      select case(trim(ALGO))
      case('SLOAN')
         JCNTL(1) = 0  
      case('RCM')
         JCNTL(1) = 1
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      JCNTL(2) = 0
      WEIGHT(1) = 2.0
      WEIGHT(2) = 1.0

! ANALYSE ET COMPLETION DE LA STRUCTURE DE LA MATRICE
      CALL MC60AD(N, LIRN, IRN, ICPTR, ICNTL, IW, INFO)
      if(INFO(1) /= 0) then
!          WRITE(*,*) INFO(1)
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif

! ZONE OBSCURE UTILISANT DES SUPERVARIABLES
      CALL MC60BD(N,LIRN,IRN,ICPTR,NSUP,SVAR,VARS,IW)

! ZONE OBSCURE UTILISANT DES SUPERVARIABLES
      CALL MC60CD(N,NSUP,LIRN,IRN,ICPTR,VARS,JCNTL,PERMSV,WEIGHT,
     &            PAIR,INFO,IW,W)

! ZONE OBSCURE UTILISANT DES SUPERVARIABLES
      CALL MC60FD(N,NSUP,LIRN,IRN,ICPTR,VARS,PERMSV,IW,RINFO)

! CONSTRUCTION DE LA PERMUTATION
      CALL MC60DD(N,NSUP,SVAR,VARS,PERMSV,PERM,IW)

! DESALLOCATION DE LA MEMOIRE
      deallocate(IW)
      deallocate(PAIR)
      deallocate(VARS)
      deallocate(SVAR)
      deallocate(PERMSV)

      err = OK()
      return
      end subroutine MC60Reordering    
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MetisReordering(M, perm, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)               :: M
      integer, dimension(:), intent(inout)      :: PERM
      integer, intent(out)                      :: err  
      
! VARIABLES
      integer, dimension(:), pointer            :: xadj        => NULL()
      integer, dimension(:), pointer            :: adjncy      => NULL()
      integer, dimension(:), pointer            :: iperm       => NULL()
      integer, dimension(8)                     :: options     = 0
      integer                                   :: numflag     = 0
      integer                                   :: n           = 0
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! VERIFICATION  
      if(M%rowDim <1 .or. M%colDim < 1)then 
         err = DIMENSION_ERR()
         message = 'Matrice vide, l''ordre est certainement optimale'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! INITIALISATION
      from    = 'MetisReordering'
      message = ''
      
! CONVERSION ET ACQUISITION DU GRAPHE D'ADJASCENCE DE LA MATRICE
      select case(trim(M%storage))
      case('DCCS')
         call matConvert(M,'CCS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         xadj   => M%colPtr
         adjncy => M%rowInd
         n      =  M%colDim
         
      case('DCRS')
         call matConvert(M,'CRS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         xadj   => M%rowPtr
         adjncy => M%colInd
         n      =  M%rowDim
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
         
      end select
      
! ALLOCATION 
      allocate(iperm(n), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message='Memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! CONFIGURATION DE METIS
! OPTIONS PAR DEFAUT => BOUM! POW! BEDANG! BREF, C'EST MAUVAIS...
!       options = 0
! OPTIONS    
      options(1) = 1
      options(2) = 3
      options(3) = 1
      options(4) = 2
      options(5) = 0
      options(6) = 1
      options(7) = 200
      options(8) = 1
      
! NUMEROTATION FORTRAN 
      numflag = 1
      
! APPEL A METIS
      call METIS_NODEND(n, xadj, adjncy, numflag, options, perm, iperm)
      
! DESALLOCATION ET REMISE A ZERO DES INDIRECTIONS
      deallocate(iperm)
      nullify(iperm)
      nullify(xadj)
      nullify(adjncy)

! FINI!!!
      err = OK()
      return
      end subroutine MetisReordering
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ComputeRescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err

! GESTION DES ERREURS
      integer                                   :: i 
      integer                                   :: j 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! VERIFICATION  
      if(M%rowDim <1 .or. M%colDim < 1)then 
         err = DIMENSION_ERR()
         message = 'Matrice vide, l''ordre est certainement optimale'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! INITIALISATION
      from    = 'ComputeRescale'
      message = ''
      
! REMISE A L'ECHELLE
! CONVERSION ET ACQUISITION DU GRAPHE D'ADJASCENCE DE LA MATRICE
      select case(trim(M%storage))
      case('DCCS')
         call matConvert(M,'CCS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CCS_ComputeRescale(M, LS, RS, err)
         
      case('CCS')
         call CCS_ComputeRescale(M, LS, RS, err)
         
      case('DCRS')
         call matConvert(M,'CRS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CRS_ComputeRescale(M, LS, RS, err)
         
      case('CRS')
         call CRS_ComputeRescale(M, LS, RS, err)
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
         
      end select      
      
! VERIFICATION 
      err = OK()
      if(MINVAL(LS(1:M%rowDim))==0.0d0) err = DIVIDE_BY_ZERO_ERR()
      if(MINVAL(RS(1:M%colDim))==0.0d0) err = DIVIDE_BY_ZERO_ERR()  
      if(err /= 0) call WriteErrMessage(err,'ComputeRescale')
      
      return 
      end subroutine ComputeRescale
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CRS_ComputeRescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      double precision                          :: dtmp
      
! REMISE A L'ECHELLE 0 A 1
      LS = 0.0d0
      RS = 0.0d0

! CALCUL DES NORMES INF DE CHAQUE LIGNE ET DE CHAQUE COLONNE
      do i = 1, M%rowDim        
         do j = M%rowPtr(i), M%rowPtr(i+1) - 1
            dtmp = DSQRT(ABS(M%val(j)))
            if(dtmp > LS(i))           LS(i)           = dtmp
            if(dtmp > RS(M%colInd(j))) RS(M%colInd(j)) = dtmp
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CRS_ComputeRescale      
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CCS_ComputeRescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      double precision                          :: dtmp
      
! REMISE A L'ECHELLE 0 A 1
      LS = 0.0d0
      RS = 0.0d0

! CALCUL DES NORMES INF DE CHAQUE LIGNE ET DE CHAQUE COLONNE
      do i = 1, M%colDim        
         do j = M%colPtr(i), M%colPtr(i+1) - 1
            dtmp = dsqrt(abs(M%val(j)))
            if(dtmp > RS(i))           RS(i)           = dtmp
            if(dtmp > LS(M%rowInd(j))) LS(M%rowInd(j)) = dtmp
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CCS_ComputeRescale        
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Rescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! VERIFICATION  
      if(M%rowDim <1 .or. M%colDim < 1)then 
         err = DIMENSION_ERR()
         message = 'Matrice vide, l''ordre est certainement optimale'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! INITIALISATION
      from    = 'Rescale'
      message = ''
      
! REMISE A L'ECHELLE
! CONVERSION ET ACQUISITION DU GRAPHE D'ADJASCENCE DE LA MATRICE
      select case(trim(M%storage))
      case('DCCS')
         call matConvert(M,'CCS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CCS_Rescale(M, LS, RS, err)
         
      case('CCS')
         call CCS_Rescale(M, LS, RS, err)
         
      case('DCRS')
         call matConvert(M,'CRS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CRS_Rescale(M, LS, RS, err)
         
      case('CRS')
         call CRS_Rescale(M, LS, RS, err)
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
         
      end select      
      
      err = OK()
      return 
      end subroutine Rescale
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CRS_Rescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 

! REMISE A L'ECHELLE
      do i = 1, M%rowDim
         do j = M%rowPtr(i), M%rowPtr(i+1) - 1
            M%val(j) = M%val(j)/(LS(i)*RS(M%colInd(j)))
!             if(ABS(M%val(j)) < epsilon(1.0d0)) M%val(j) = 0.0d0
!             if(M%val(j)==0.0d0 .and. i==M%colInd(j)) M%val(j) = 1.0d-13
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CRS_Rescale      
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CCS_Rescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 

! REMISE A L'ECHELLE
      do i = 1, M%colDim
         do j = M%colPtr(i), M%colPtr(i+1) - 1
            M%val(j) = M%val(j)/(RS(i)*LS(M%rowInd(j)))
!             if(ABS(M%val(j)) < epsilon(1.0d0)) M%val(j) = 0.0d0
!             if(M%val(j)==0.0d0 .and. i==M%rowInd(j)) M%val(j) = 1.0d-13
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CCS_Rescale       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Unrescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! VERIFICATION  
      if(M%rowDim <1 .or. M%colDim < 1)then 
         err = DIMENSION_ERR()
         message = 'Matrice vide, l''ordre est certainement optimale'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! INITIALISATION
      from    = 'Unrescale'
      message = ''
      
! REMISE A L'ECHELLE
! CONVERSION ET ACQUISITION DU GRAPHE D'ADJASCENCE DE LA MATRICE
      select case(trim(M%storage))
      case('DCCS')
         call matConvert(M,'CCS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CCS_Unrescale(M, LS, RS, err)
         
      case('CCS')
         call CCS_Unrescale(M, LS, RS, err)
         
      case('DCRS')
         call matConvert(M,'CRS',err)
         if(err /= 0) then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, from)
            return
         endif
         
         call CRS_Unrescale(M, LS, RS, err)
         
      case('CRS')
         call CRS_Unrescale(M, LS, RS, err)
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
         
      end select      
      
      err = OK()
      return 
      end subroutine Unrescale      
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CRS_Unrescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      
! REMISE A L'ETAT INITIAL
      do i = 1, M%rowDim
         do j = M%rowPtr(i), M%rowPtr(i+1) - 1
            M%val(j) = M%val(j)*(LS(i)*RS(M%colInd(j)))
!             if(ABS(M%val(j)) < epsilon(1.0d0)) M%val(j) = 0.0d0
!             if(M%val(j)==0.0d0 .and. i==M%colInd(j)) M%val(j) = 1.0d-13
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CRS_Unrescale      
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine CCS_Unrescale(M, LS, RS, err)
      implicit none 
! ARGUMENTS
      type(Matrix), intent(inout)                     :: M
      double precision, dimension(:), intent(inout)   :: LS
      double precision, dimension(:), intent(inout)   :: RS
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 

! REMISE A L'ETAT INITIAL
      do i = 1, M%colDim
         do j = M%colPtr(i), M%colPtr(i+1) - 1
            M%val(j) = M%val(j)*(RS(i)*LS(M%rowInd(j)))
!             if(ABS(M%val(j)) < epsilon(1.0d0)) M%val(j) = 0.0d0
!             if(M%val(j)==0.0d0 .and. i==M%rowInd(j)) M%val(j) = 1.0d-13
         enddo 
      enddo
      
      err = OK()
      return
      end subroutine CCS_Unrescale             
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delMat(M, err)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(out)                       :: err

! VARIABLES 
      integer                                    :: i           = 0
      integer                                    :: MDim

      type(dynMatElm), pointer                   :: current   =>NULL()

! DESALLOCATION DE LA MEMOIRE
      if (associated(M%Val))then
         deallocate(M%Val)
         nullify(M%Val)
      endif 

      if (associated(M%rowInd))then 
         deallocate(M%rowInd)
         nullify(M%rowInd)
      endif

      if (associated(M%colInd))then 
         deallocate(M%colInd)
         nullify(M%colInd)
      endif 

      if (associated(M%rowPtr))then 
         deallocate(M%rowPtr)
         nullify(M%rowPtr)
      endif

      if (associated(M%colPtr))then 
         deallocate(M%colPtr)
         nullify(M%colPtr)
      endif 

      if(associated(M%dynMat))then
         if(trim(M%storage) == 'DCCS')then
            MDim = M%colDim
         else
            MDim = M%rowDim
         endif

         do i=1,MDim
            current => M%dynMat(i)%first

            do while (associated(current))
               M%dynMat(i)%first => current%next
               nullify(current%next)
               deallocate(current)
               current => M%dynMat(i)%first
            enddo
         enddo
         deallocate(M%dynMat)
         nullify(M%dynMat)
      endif 

#ifdef HSL_
      if(associated(M%ZD11Mat))then
         if(allocated(M%ZD11Mat%val))then
            deallocate(M%ZD11Mat%val)
         endif 

         if(associated(M%ZD11Mat%row))then
            deallocate(M%ZD11Mat%row)
            nullify(M%ZD11Mat%row)
         endif

         if(associated(M%ZD11Mat%col))then
            deallocate(M%ZD11Mat%col)
            nullify(M%ZD11Mat%col)
         endif

         if(associated(M%ZD11Mat%ptr))then
            deallocate(M%ZD11Mat%ptr)
            nullify(M%ZD11Mat%ptr)
         endif

         deallocate(M%ZD11Mat)
         nullify(M%ZD11Mat)
      endif
#endif

! INITIALISATION
      M%storage = '        '
      M%nnz     = 0
      M%rowDim  = 0
      M%colDim  = 0
      M%dynNnz  = 0

      err = OK()
      return
      end subroutine  delMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine shiftMatBase(M, shift)
      implicit none
! ARGUMENTS
      type(Matrix), intent(inout)                :: M
      integer, intent(in)                        :: shift

! VARIABLES
      integer                                    :: i           = 0

! ASSERTION : LA MATRICE M EST INITIALISEE

! APPLICATION DU SHIFT SELON LE FORMAT SI GERE OU EXISTANT
      select case(trim(M%storage))
#ifdef HSL_
      case ('ZD11')
         do i=1, M%ZD11Mat%ne
            M%ZD11Mat%row(i) = M%ZD11Mat%row(i) + shift
            M%ZD11Mat%col(i) = M%ZD11Mat%col(i) + shift
         enddo
#endif
      case ('CCS')
         do i=1, M%nnz
            M%rowInd(i) = M%rowInd(i) + shift
         enddo 

         do i=1, M%colDim + 1
            M%colPtr(i) = M%colPtr(i) + shift
         enddo

      case ('CRS')
         do i=1, M%nnz
            M%colInd(i) = M%colInd(i) + shift
         enddo 

         do i=1, M%rowDim + 1
            M%rowPtr(i) = M%rowPtr(i) + shift
         enddo

      case ('DCCS')
         call WriteErrMessage(INVALID_ARG_ERR(), 'shiftMatBase')

      case ('DCRS')
         call WriteErrMessage(INVALID_ARG_ERR(), 'shiftMatBase')
      
      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'shiftMatBase')
      end select

      return
      end subroutine shiftMatBase
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteMat(M,name)
! ARGUMENT(S)
      type(Matrix), intent(inout)               :: M
      character(len=*), intent(in)              :: name

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: err
      integer                                   :: MOUTPUT

! IMPRESSION
      MOUTPUT =  IOS_OMATRIX
      open(unit = MOUTPUT, file = trim(name)//'.mat', action='write') 
      write(MOUTPUT,'(a)') '# Daryl : Fichier de matrices'

      if(trim(M%storage) == 'DCRS')then
         call matConvert(M,'CRS', err) 
         if(err /= OK())then
            call WriteErrMessage(DOMAIN_ERR(), 'WriteMat')
            return
         endif
      endif

      if(trim(M%storage) == 'DCCS')then
         call matConvert(M,'CCS', err)
         if(err /= OK())then
            call WriteErrMessage(DOMAIN_ERR(), 'WriteMat')
            return
         endif
      endif 

! LE TYPE D'EMMAGASINAGE
      write(MOUTPUT,'(a)') trim(M%storage)

! LES DIMENSIONS ET LE NOMBRE D'ELEMENTS
      write(MOUTPUT,'(i0,1x,i0,1x,i0)') M%rowDim, M%colDim, M%nnz

      select case(trim(M%storage))
      case('CRS')
! TABLE SUPPLEMENTAIRE (FORMAT ZD11 SEULEMENT)
         write(MOUTPUT,'(i0)') 0
! LES POINTEURS SUR LES LIGNES
         write(MOUTPUT,'(i0)') M%rowDim + 1
         do i = 1, M%rowDim + 1
            write(MOUTPUT,'(i0)') M%rowPtr(i)
         enddo 
! LES INDICES DE COLONNES
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(i0)') M%colInd(i)
         enddo
! LES VALEURS
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(E23.16)') M%Val(i)
         enddo

      case('CCS')
! TABLE SUPPLEMENTAIRE (FORMAT ZD11 SEULEMENT)
         write(MOUTPUT,'(i0)') 0
! LES INDICES DE LIGNES
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(i0)') M%rowInd(i)
         enddo 
! LES POINTEURS SUR LES COLONNES
         write(MOUTPUT,'(i0)') M%colDim + 1
         do i = 1, M%colDim + 1
            write(MOUTPUT,'(i0)') M%colPtr(i)
         enddo 
! LES VALEURS
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(E23.16)') M%Val(i)
         enddo
#ifdef HSL_
      case('ZD11')
! TABLE SUPPLEMENTAIRE (POINTEURS SUR LES LIGNES)
         write(MOUTPUT,'(i0)') M%rowDim + 1
         do i = 1, M%rowDim + 1
            write(MOUTPUT,'(i0)') M%ZD11Mat%ptr(i)
         enddo
! LES INDICES DE LIGNES
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(i0)') M%ZD11Mat%row(i)
         enddo 
! LES INDICES DE COLONNES
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(i0)') M%ZD11Mat%col(i)
         enddo
! LES VALEURS
         write(MOUTPUT,'(i0)') M%nnz
         do i = 1, M%nnz
            write(MOUTPUT,'(E23.16)') M%ZD11Mat%Val(i)
         enddo
#endif
      end select

      close(MOUTPUT)
      return
      end subroutine WriteMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadMat(M,name)
! ARGUMENT(S)
      type(Matrix), intent(inout)               :: M
      character(len=*), intent(in)              :: name

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: err
      integer                                   :: MINPUT
      integer                                   :: iTmp
      integer                                   :: rowDim
      integer                                   :: colDim
      integer                                   :: nnz
      character(len=72)                         :: buffer

! DESALLOCATION DE LA MATRICE M
      call delMat(M, err)

! CHARGEMENT DU FICHIER name.mat DANS M
      MINPUT = IOS_IMATRIX
      open(unit = MINPUT, file = trim(name)//'.mat', action='read')
      rewind(MINPUT)
! LECTURE DE L'ENTETE
      read(MINPUT,*) buffer

! LE TYPE D'EMMAGASINAGE
      read(MINPUT,*) buffer

! LES DIMENSIONS ET LE NOMBRE D'ELEMENTS
      read(MINPUT,*) rowDim, colDim, nnz

! ALLOCATION
      call newMat( M, rowDim, colDim, nnz, trim(buffer), err)
      if(err /= OK())then
         call WriteErrMessage(err, 'ReadMat')
         return
      endif

      select case(trim(M%storage))
      case('CRS')
! TABLE SUPPLEMENTAIRE (FORMAT ZD11 SEULEMENT)
         read(MINPUT,*) iTmp
! LES POINTEURS SUR LES LIGNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%rowPtr(i)
         enddo 
! LES INDICES DE COLONNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%colInd(i)
         enddo
! LES VALEURS
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%Val(i)
         enddo

      case('CCS')
! TABLE SUPPLEMENTAIRE (FORMAT ZD11 SEULEMENT)
         read(MINPUT,*) iTmp
! LES INDICES DE LIGNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%rowInd(i)
         enddo 
! LES POINTEURS SUR LES COLONNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%colPtr(i)
         enddo 
! LES VALEURS
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%Val(i)
         enddo
#ifdef HSL_
      case('ZD11')
! TABLE SUPPLEMENTAIRE (POINTEURS SUR LES LIGNES)
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%ZD11Mat%ptr(i)
         enddo
! LES INDICES DE LIGNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%ZD11Mat%row(i)
         enddo 
! LES INDICES DE COLONNES
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%ZD11Mat%col(i)
         enddo
! LES VALEURS
         read(MINPUT,*) iTmp
         do i = 1, iTmp
            read(MINPUT,*) M%ZD11Mat%Val(i)
         enddo
#endif
      end select

      close(MINPUT)
      return
      end subroutine ReadMat
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortByCol
     &  (
     &   rowTbl, colTbl, coefTbl, left, right
     &  )
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: rowTbl 
      integer, dimension(:)                      :: colTbl
      double precision, dimension(:)             :: coefTbl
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
         pivot = colTbl((i+j)/2)

         do while (i <= j)
            do while (colTbl(i) < pivot) 
               i = i+1
            enddo

            do while (colTbl(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j)then
! DES LIGNES
               itmp    = rowTbl(i)
               rowTbl(i) = rowTbl(j)
               rowTbl(j) = itmp
! DES COLONNES
               itmp    = colTbl(i)
               colTbl(i) = colTbl(j)
               colTbl(j) = itmp
! DES coefICIENTS
               dtmp    = coefTbl(i)
               coefTbl(i) = coefTbl(j)
               coefTbl(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortByCol(rowTbl, colTbl, coefTbl, left, j)
         call qsortByCol(rowTbl, colTbl, coefTbl, i, right)
      endif
      end subroutine qsortByCol
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortTblCoef(tbl, coefTbl, left, right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: tbl
      double precision, dimension(:)             :: coefTbl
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
               itmp    = tbl(i)
               tbl(i) = tbl(j)
               tbl(j) = itmp

! DES coefICIENTS
               dtmp    = coefTbl(i)
               coefTbl(i) = coefTbl(j)
               coefTbl(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortTblCoef(tbl, coefTbl, left, j)
         call qsortTblCoef(tbl, coefTbl, i, right)
      endif
      end subroutine qsortTblCoef
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteVect(V,name)
! ARGUMENT(S)
      double precision, dimension(:),intent(inout)   :: V
      character(len=*), intent(in)                   :: name

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: err

! IMPRESSION
      open(unit = IOS_VAR, file = trim(name)//'.mat', action='write') 
      write(IOS_VAR,'(a)') '# Daryl : Fichier de vecteurs'

! LE TYPE D'EMMAGASINAGE
      write(IOS_VAR,'(a)') 'storage'

! LES DIMENSIONS ET LE NOMBRE D'ELEMENTS
      write(IOS_VAR,'(i0)') size(V)

! LES VALEURS
      do i = 1, size(V)
         write(IOS_VAR,'(E23.16)') V(i)
      enddo

      close(IOS_VAR)
      return
      end subroutine WriteVect
!======================================================================!
!                                                                      !
!======================================================================!
      end module MatrixMod
