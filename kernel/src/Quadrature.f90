      module QuadratureMod
      use ErrorMod
      use IOStreamMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
! CONSTANTE CONTENANT LE NOMBRE MAXIMAL DE POINTS DE QUADRATURES.
      integer, parameter                       :: MAXQUAD       = 512

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: QuadratureData
      private
! DEGRE DE PRECISION 
      integer                                  :: DegOfPrec     = 0

! QUADRATURE 1D
      integer                                  :: MaxDeg1D      = 0
      integer                                  :: NbQuad1D      = 0
      double precision, dimension(:,:), pointer:: QuadPoints1D  =>NULL() 
      double precision, dimension(:), pointer  :: QuadWeights1D =>NULL()

! QUADRATURE 2D
      integer                                  :: MaxDeg2D      = 0
      integer                                  :: NbQuad2D      = 0
      double precision, dimension(:,:), pointer:: QuadPoints2D  =>NULL() 
      double precision, dimension(:), pointer  :: QuadWeights2D =>NULL()

! QUADRATURE 3D
      integer                                  :: MaxDeg3D      = 0
      integer                                  :: NbQuad3D      = 0
      double precision, dimension(:,:), pointer:: QuadPoints3D  =>NULL() 
      double precision, dimension(:), pointer  :: QuadWeights3D =>NULL()

! GESTION DE L'INITIALISATION
      logical                                  :: INITIALIZED   =.false.
      end type QuadratureData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: Quadrature1D
      private                                   :: Quadrature2D
      private                                   :: Quadrature3D
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine QuadratureInitialize(QD, DegPrec, err)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)       :: QD
      integer, intent(in)                       :: DegPrec
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: D

! VERIFICATION(S)
      if(QD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage
     &   (err, 'QuadratureInitialize', 'Module deja initialise')
         return
      endif

      if(DegPrec < 0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'QuadratureInitialize', 'DegPrec < 0')
         return
      endif

      open(unit=IOS_QUAD1D, file=IOS_QUAD1DFILE, action='read')
      rewind(IOS_QUAD1D)
      read(IOS_QUAD1D,*) QD%MaxDeg1D
      close(IOS_QUAD1D)

      open(unit=IOS_QUAD2D, file=IOS_QUAD2DFILE, action='read')
      rewind(IOS_QUAD2D)
      read(IOS_QUAD2D,*) QD%MaxDeg2D
      close(IOS_QUAD2D)

      open(unit=IOS_QUAD3D, file=IOS_QUAD3DFILE, action='read')
      rewind(IOS_QUAD3D)
      read(IOS_QUAD3D,*) QD%MaxDeg3D
      close(IOS_QUAD3D)

      if(QD%MaxDeg1D /= QD%MaxDeg2D .or. QD%MaxDeg1D /= QD%MaxDeg3D)then
         err = FAILURE()
         call WriteErrMessage
     &   (
     &   err,'QuadratureInitialize',
     &   'Le degre maximal des quadratures n''est pas unique.'
     &   )
         return
      endif

      if(DegPrec > QD%MaxDeg1D) then
         err = RANGE_ERR()
         call WriteErrMessage
     &   (
     &   err,'QuadratureInitialize',
     &   'Le degre de precision depasse le degre de precision maximal.'
     &   )
         return
      endif

! INITIALISATION DES QUADRATURES
      call Quadrature1D(QD, DegPrec, err)
      call Quadrature2D(QD, DegPrec, err)
      call Quadrature3D(QD, DegPrec, err)

      QD%DegOfPrec = DegPrec
      QD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine QuadratureInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isQuadratureInitialized(QD)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)       :: QD

      isQuadratureInitialized = QD%INITIALIZED
      return
      end function isQuadratureInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine QuadratureFinalize(QD, err)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)       :: QD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. QD%INITIALIZED)then 
         err = OK()
         return
      endif
 
! DESALLOCATION
      deallocate(QD%QuadPoints1D)
      deallocate(QD%QuadWeights1D)

      deallocate(QD%QuadPoints2D)
      deallocate(QD%QuadWeights2D)

      deallocate(QD%QuadPoints3D)
      deallocate(QD%QuadWeights3D)

! REINITIALISATION
      nullify(QD%QuadPoints1D)
      nullify(QD%QuadWeights1D)

      nullify(QD%QuadPoints2D)
      nullify(QD%QuadWeights2D)

      nullify(QD%QuadPoints3D)
      nullify(QD%QuadWeights3D)

      QD%DegOfPrec   = 0
      QD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine QuadratureFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getQuadNbPoint(QD, D, err)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)       :: QD
      integer                                   :: D
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. QD%INITIALIZED)then
         getQuadNbPoint = 0
         err = FAILURE()
         call WriteErrMessage
     &   (err,'getQuadNbPoint', 'Module non initialise')
         return
      endif

! CORPS DE LA FONCTION 
      select case(D)
      case(1)
         getQuadNbPoint = QD%NbQuad1D
         
      case(2)
         getQuadNbPoint = QD%NbQuad2D

      case(3)
         getQuadNbPoint = QD%NbQuad3D

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'getQuadNbPoint')

      end select

      err = OK()
      return
      end function getQuadNbPoint
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getQuadPoint(QD, D, Points, err)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)                    :: QD
      integer, intent(in)                                    :: D
      double precision, dimension(:,:), pointer, intent(out) :: Points
      integer, intent(out)                                   :: err

! VERIFICATIONS
      if(.not. QD%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage
     &   (err,'getQuadPoints', 'Module non initialise')
         return
      endif

! CORPS DE LA FONCTION 
      select case(D)
      case(1)
         Points => QD%QuadPoints1D
         
      case(2)
         Points => QD%QuadPoints2D

      case(3)
         Points => QD%QuadPoints3D

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'getQuadPoints')

      end select

      err = OK()
      return
      end subroutine getQuadPoint
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getQuadWeight(QD, D, Weights, err)
      implicit none
! ARGUMENTS
      type(QuadratureData), intent(inout)                  :: QD
      integer, intent(in)                                  :: D
      double precision, dimension(:), pointer, intent(out) :: Weights
      integer, intent(out)                                 :: err

! VERIFICATIONS
      if(.not. QD%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage
     &   (err,'getQuadWeights', 'Module non initialise')
         return
      endif

! CORPS DE LA FONCTION 
      select case(D)
      case(1)
         Weights => QD%QuadWeights1D
         
      case(2)
         Weights => QD%QuadWeights2D

      case(3)
         Weights => QD%QuadWeights3D

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'getQuadWeights')

      end select

      err = OK()
      return
      end subroutine getQuadWeight
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Quadrature1D(QD, DegPrec, err)
! ARGUMENTS
      type(QuadratureData)                      :: QD
      integer, intent(in)                       :: DegPrec
      integer, intent(out)                      :: err

! VARIABLES
      integer, dimension(2)                     :: idum
      double precision, dimension(2)            :: ddum
      integer                                   :: i 
      integer, dimension(2)                     :: QPID

! CORPS DE LA FONCTION
! ACQUISITION DE LA TAILLE DES TABLES
      open(unit=IOS_QUAD1D, file=IOS_QUAD1DFILE, action='read')
      rewind(IOS_QUAD1D)
      read(IOS_QUAD1D,*) QD%MaxDeg1D

      do i =1, QD%MaxDeg1D
         read(IOS_QUAD1D,*) idum
         if(i == DegPrec) QPID = idum
      enddo

      QD%NbQuad1D = QPID(2) - QPID(1) + 1


! ALLOCATION ET INITIALISATION
      allocate(QD%QuadPoints1D(1,QD%NbQuad1D+1), stat=err)
      if(err == 0) allocate(QD%QuadWeights1D(QD%NbQuad1D+1), stat=err)

      if(err /=0)then
         close(IOS_QUAD1D)
         err = MEMORY_ERR()
         call WriteErrMessage
     &   (err,'QuadratureInitialize', 'Memoire insufficante')
         return
      endif

! CHARGEMENT DU FICHIER DE DONNEES DE LA QUADRATURE
      do i = 1, QPID(1)-1
         read(IOS_QUAD1D,*) ddum
      enddo 

      do i = 1, QD%NbQuad1D
         read(IOS_QUAD1D,*) QD%QuadPoints1D(1,i), QD%QuadWeights1D(i)
      enddo

      close(IOS_QUAD1D)

      err = OK()
      end subroutine Quadrature1D
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Quadrature2D(QD, DegPrec, err)
! ARGUMENTS
      type(QuadratureData)                      :: QD
      integer, intent(in)                       :: DegPrec
      integer, intent(out)                      :: err

! VARIABLES
      integer, dimension(2)                     :: idum
      double precision, dimension(3)            :: ddum
      integer                                   :: i 
      integer, dimension(2)                     :: QPID

! CORPS DE LA FONCTION
! ACQUISITION DE LA TAILLE DES TABLES
      open(unit=IOS_QUAD2D, file=IOS_QUAD2DFILE, action='read')
      rewind(IOS_QUAD2D)
      read(IOS_QUAD2D,*) QD%MaxDeg2D

      do i =1, QD%MaxDeg2D
         read(IOS_QUAD2D,*) idum
         if(i == DegPrec)  QPID = idum
      enddo

      QD%NbQuad2D = QPID(2) - QPID(1) + 1


! ALLOCATION ET INITIALISATION
      allocate(QD%QuadPoints2D(2,QD%NbQuad2D+1), stat=err)
      if(err == 0) allocate(QD%QuadWeights2D(QD%NbQuad2D+1), stat=err)

      if(err /=0)then
         close(IOS_QUAD2D)
         err = MEMORY_ERR()
         call WriteErrMessage
     &   (err,'QuadratureInitialize', 'Memoire insufficante')
         return
      endif

! CHARGEMENT DU FICHIER DE DONNEES DE LA QUADRATURE
      do i = 1, QPID(1)-1
         read(IOS_QUAD2D,*) ddum
      enddo 

      do i = 1, QD%NbQuad2D
         read(IOS_QUAD2D,*) QD%QuadPoints2D(:,i), QD%QuadWeights2D(i)
      enddo

      close(IOS_QUAD2D)

      err = OK()
      end subroutine Quadrature2D
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Quadrature3D(QD, DegPrec, err)
! ARGUMENTS
      type(QuadratureData)                      :: QD
      integer, intent(in)                       :: DegPrec
      integer, intent(out)                      :: err

! VARIABLES
      integer, dimension(2)                     :: idum
      double precision, dimension(3)            :: ddum
      integer                                   :: i 
      integer, dimension(2)                     :: QPID

! CORPS DE LA FONCTION
! ACQUISITION DE LA TAILLE DES TABLES
      open(unit=IOS_QUAD3D, file=IOS_QUAD3DFILE, action='read')
      rewind(IOS_QUAD3D)
      read(IOS_QUAD3D,*) QD%MaxDeg3D

      do i =1, QD%MaxDeg3D
         read(IOS_QUAD3D,*) idum
         if(i == DegPrec)  QPID = idum
      enddo

      QD%NbQuad3D = QPID(2) - QPID(1) + 1


! ALLOCATION ET INITIALISATION
      allocate(QD%QuadPoints3D(3,QD%NbQuad3D+1), stat=err)
      if(err == 0) allocate(QD%QuadWeights3D(QD%NbQuad3D+1), stat=err)

      if(err /=0)then
         close(IOS_QUAD3D)
         err = MEMORY_ERR()
         call WriteErrMessage
     &   (err,'QuadratureInitialize', 'Memoire insufficante')
         return
      endif

! CHARGEMENT DU FICHIER DE DONNEES DE LA QUADRATURE
      do i = 1, QPID(1)-1
         read(IOS_QUAD3D,*) ddum
      enddo 

      do i = 1, QD%NbQuad3D
         read(IOS_QUAD3D,*) QD%QuadPoints3D(:,i), QD%QuadWeights3D(i)
      enddo

      close(IOS_QUAD3D)

      err = OK()
      end subroutine Quadrature3D
!======================================================================!
!                                                                      !
!======================================================================!
      end module QuadratureMod