      module DerivativeRecoveryMod
      use ErrorMod
      use IOStreamMod
      use ElementMod
      use FittingMod
      use NodalInterpolationMod
      use MeshMod
      use QuadratureMod
      use TransformMod

      implicit none 

!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
! POINTS D'ECHANTILLONAGE
      double precision,dimension(3,29), parameter, private :: SplPt =
     & reshape([
     &2.500000000000000d-01,2.500000000000000d-01,2.500000000000000d-01,
     &0.1381966011250105d00,0.1381966011250105d00,0.1381966011250105d00,
     &0.1381966011250105d00,0.1381966011250105d00,0.5854101966249685d00,
     &0.1381966011250105d00,0.5854101966249685d00,0.1381966011250105d00,
     &0.5854101966249685d00,0.1381966011250105d00,0.1381966011250105d00,
     &5.441518440112253d-01,2.939988006316229d-01,3.420279323676642d-02, 
     &5.441518440112253d-01,7.067972415939690d-02,8.139566701467027d-02,
     &1.225148226554413d-01,5.659331650728009d-01,6.583868706004442d-02,
     &1.225148226554413d-01,1.360549768028460d-01,1.566826373368183d-01,
     &5.441518440112253d-01,2.939988006316229d-01,1.276465621203854d-01,
     &5.441518440112253d-01,7.067972415939690d-02,3.037727648147076d-01,
     &1.225148226554413d-01,5.659331650728009d-01,2.457133252117134d-01,
     &1.225148226554413d-01,1.360549768028460d-01,5.847475632048944d-01,
     &0.7716429020672371d00,0.0761190326442543d00,0.0761190326442543d00,
     &0.0761190326442543d00,0.7716429020672371d00,0.0761190326442543d00,
     &0.0761190326442543d00,0.0761190326442543d00,0.7716429020672371d00,
     &0.0761190326442543d00,0.0761190326442543d00,0.0761190326442543d00,
     &0.1197005277978019d00,7.183164526766925d-02,0.4042339134672644d00,
     &0.1197005277978019d00,0.4042339134672644d00,7.183164526766925d-02,
     &0.1197005277978019d00,0.4042339134672644d00,0.4042339134672644d00,
     &7.183164526766925d-02,0.1197005277978019d00,0.4042339134672644d00,
     &7.183164526766925d-02,0.4042339134672644d00,0.1197005277978019d00,
     &7.183164526766925d-02,0.4042339134672644d00,0.4042339134672644d00,
     &0.4042339134672644d00,0.1197005277978019d00,7.183164526766925d-02,
     &0.4042339134672644d00,0.1197005277978019d00,0.4042339134672644d00,
     &0.4042339134672644d00,7.183164526766925d-02,0.1197005277978019d00,
     &0.4042339134672644d00,7.183164526766925d-02,0.4042339134672644d00,
     &0.4042339134672644d00,0.4042339134672644d00,0.1197005277978019d00,
     &0.4042339134672644d00,0.4042339134672644d00,7.183164526766925d-02]
     &,[3,29])
      integer, parameter, private                        :: nbSplPt = 29
      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: SimpleLinearFitting
      private                                   :: DoubleLinearFitting
      private                                   :: QuadraticFitting
      private                                   :: DoubleL2Projection
      private                                   :: MarchandiseRemacle

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine LinearDerivativeRecovery
     &  (
     &  QD, MD, ED, Var, RecType, SOL, GradGk, HesGk, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      character(len=*)                                :: RecType
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err

! AIGUILLAGE 
      select case(trim(RecType))
      case('SLF')
         call SimpleLinearFitting(QD,MD,ED,Var,SOL,GradGk,HesGk,err)

      case('DLF')
         call DoubleLinearFitting(QD,MD,ED,Var,SOL,GradGk,HesGk,err)

      case('QF')
         call QuadraticFitting(QD,MD,ED,Var,SOL,GradGk,HesGk,err)

      case('MR')
         call MarchandiseRemacle(QD,MD,ED,Var,SOL,GradGk,HesGk,err)

      case('DL2P')
         call DoubleL2Projection(QD,MD,ED,Var,SOL,GradGk,HesGk,err)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'P1GradHesRec')
         return
      end select

      err = OK()
      return
      end subroutine LinearDerivativeRecovery
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SimpleLinearFitting
     & (
     & QD, MD, ED, Var, SOL, GradGk, HesGk, err
     & )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err
      

! VARIABLES
      type(RegressionData)                      :: RD
      double precision, dimension(3,3)          :: Bk
      integer, dimension(MAXNBELDOF)            :: elVertInd
      integer, dimension(MAXNBELDOF)            :: elNumbr
      double precision, dimension(3,MAXNBELDOF) :: elVert
      
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()
      double precision, dimension(:,:), pointer :: coord        =>NULL()

      double precision, dimension(:,:), pointer :: GradGPi      =>NULL()
      double precision, dimension(:,:), pointer :: Pi           =>NULL()

      character(len=16)                         :: GPhiType
      double precision,dimension(MAXNBELDOF)    :: G 
      type(NodalInterp)                         :: NIG

      double precision, dimension(:,:), pointer :: GradAvr      =>NULL()
      double precision,dimension(:,:,:),pointer :: HesAvr       =>NULL()
      double precision                          :: jac
      double precision                          :: vol

      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n

      integer                                   :: FIND
      integer                                   :: LIND

      integer                                   :: elNbVert
      integer                                   :: nbGeoNode

      integer                                   :: nbPi
      integer                                   :: elNbPi

      integer                                   :: MinNbPi
      integer                                   :: MaxNbPi

      integer                                   :: nbNeighbor
      integer                                   :: MaxNbNeighbor
      integer                                   :: MinNbNeighbor

      integer                                   :: idum
      integer                                   :: m1
      integer                                   :: m2
      double precision                          :: ddum

! INITIALISATION
      MinNbPi = getRegressionBaseDim(1)

! RECUPERATION DE DONNEES DE L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
      call getMeshCoord(MD, coord, err)

! ANALYSE POUR ALLOCATION 
      MaxNbNeighbor = 1
      MinNbNeighbor = getMeshNbElement(MD,err) 

      do n = 1, nbGeoNode
         idum        = nodePtr(n+1) - nodePtr(n) 
         MaxNbNeighbor = MAX(MaxNbNeighbor, idum)
         MinNbNeighbor = MIN(MinNbNeighbor, idum)
      enddo 

! VERIFICATION 
      if(2*(MinNbPi/MinNbNeighbor + 1) >= nbSplPt)then 
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'SimpleLinearFitting')
         return
      endif

! NOMBRE DE POINTS D'ECHANTILLONNAGE GLOBAUX ET LOCAUX
      m1      = 2*(MinNbPi/MinNbNeighbor + 1)*MinNbNeighbor
      m2      = 2*(MinNbPi/MaxNbNeighbor + 1)*MaxNbNeighbor
      MaxNbPi = MAX(m1,m2)

! ALLOCATION 
      allocate(GradGPi(3,2*MaxNbPi), stat=err)
      if(err==0) allocate(Pi(3,2*MaxNbPi), stat=err)      

      if(err==0) call newNI(NIG, SplPt, nbSplPt, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'P1SLinearFitting')
         return
      endif

! RECONSTRUCTION DES DERIVEES DE F AVEC LA SIMPLE APPROXIMATION LINEAIRE
      do n = 1, nbGeoNode
! CONSTRUCTION DE L'ECHANTILLON
        Pi       = 0.0d0
        GradGPi  = 0.0d0
        FIND     = 0
        LIND     = 0

        nbNeighbor = nodePtr(n+1) - nodePtr(n)
        elNbPi     = 2*(MinNbPi/nbNeighbor + 1)

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! INTERVALLE DE REMPLISSAGE 
            FIND = LIND + 1
            LIND = LIND + elNbPi

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)
 
! PREPARATION DE LA REGRESSION LINEAIRE
! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, ddum, err)

! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,G,err)

! RESTRICTION DU NOMBRES DE POINTS D'ECHANTILLONAGE
            call restrictNInbPoint(NIg, elNbPi, err)
            
! INTERPOLATION DES GRADIENTS DE G
            call evalBkNIGrad(NIG, Bk, err)

! POINTS D'ECHANTIONNAGE 
            call coord2CoordK
     &      (
     &      SplPt, elNbPi, elVert, Pi(:,FIND:LIND), err
     &      )

! EVALUATION DU GRADIENT DE F AU POINTS D'ECHANTILLONNGE LOCAUX
            call InterpBkNIGrad(NIG, G, GradGPi(:,FIND:LIND), err)
         enddo
         nbPi = LIND

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA Regression
         call RegressionInitialize(RD, 1, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES AU POINT Nj 
         do i = 1, 3
            call RegressionSolve
     &      (
     &      RD, GradGPi(i,:), coord(:,n), GradGk(i,n), HesGk(i,:,n), err
     &      )
         enddo

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 

! MOYENNE DES DERIVEES CROISEES
         do i = 1, 2
            do j = i+1, 3
               HesGk(i,j,n) = 0.5d0*(HesGk(i,j,n) + HesGk(j,i,n))
               HesGk(j,i,n) = HesGk(i,j,n)
            enddo
         enddo
      enddo 

! LISSAGE AVEC LE FILTRE CHAPEAU GENERALIE
      allocate(GradAvr(3,nbGeoNode), stat=err)
      if(err==0) allocate(HesAvr(3,3,nbGeoNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'P1SLinearFitting')
         return
      endif
      
      do n = 1, nbGeoNode
! NOMBRE D'ELEMENT DANS LE PATCH
         nbNeighbor = nodePtr(n+1) - nodePtr(n)

! CALCUL DE LA MOYENNE
        GradAvr(:,n)  = 0.0d0
        HesAvr(:,:,n) = 0.0d0
        vol           = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            jac = ABS(Jacobian(elVert,err))
            vol = vol + jac
            
            do i = 1, elNbVert
               k = elVertInd(i)
               GradAvr(:,n)  = GradAvr(:,n)  + GradGk(:,k)*jac
               HesAvr(:,:,n) = HesAvr(:,:,n) + HesGk(:,:,k)*jac
            enddo
         enddo
         GradAvr(:,n)  = GradAvr(:,n)/(elNbVert*vol)
         HesAvr(:,:,n) = HesAvr(:,:,n)/(elNbVert*vol)
      enddo 
      GradGk = GradAvr
      HesGk  = HesAvr

      deallocate(GradAvr)
      deallocate(HesAvr)
      nullify(GradAvr)
      nullify(HesAvr)

! DESALLOCATION
      if(associated(GradGPi))   deallocate(GradGPi)
      if(associated(Pi))        deallocate(Pi)
      call delNI(NIG,err)
      
! DESTRUCTION REFERENCES RESTANTES
      nullify(GradGPi)
      nullify(Pi)
      nullify(nodePtr)
      nullify(elList)
      nullify(coord)

      err = OK()
      return
      end subroutine SimpleLinearFitting
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DoubleLinearFitting
     &  (
     &  QD, MD, ED, Var, SOL, GradGk, HesGk, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err
      

! VARIABLES
      type(RegressionData)                      :: RD
      double precision, dimension(3,3)          :: Bk
      integer, dimension(MAXNBELDOF)            :: elVertInd
      integer, dimension(MAXNBELDOF)            :: elNumbr
      double precision, dimension(3,MAXNBELDOF) :: elVert
      
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()
      double precision, dimension(:,:), pointer :: coord        =>NULL()
      double precision, dimension(:,:,:),pointer:: HesGPi       =>NULL()
      double precision, dimension(:,:), pointer :: GradGPi      =>NULL()
      double precision, dimension(:,:), pointer :: Pi           =>NULL()

      character(len=16)                         :: GPhiType
      double precision, dimension(MAXNBELDOF)   :: G
      type(NodalInterp)                         :: NIG  

      double precision, dimension(:,:), pointer :: GradAvr      =>NULL()
      double precision,dimension(:,:,:),pointer :: HesAvr       =>NULL()
      double precision                          :: jac
      double precision                          :: vol

      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n

      integer                                   :: FIND
      integer                                   :: LIND

      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      
      integer                                   :: nbPi
      integer                                   :: elNbPi

      integer                                   :: MinNbPi
      integer                                   :: MaxNbPi

      integer                                   :: nbNeighbor
      integer                                   :: MaxNbNeighbor
      integer                                   :: MinNbNeighbor

      integer                                   :: idum
      integer                                   :: m1
      integer                                   :: m2
      double precision                          :: ddum

! INITIALISATION
      MinNbPi = getRegressionBaseDim(1)

! RECUPERATION DE DONNEES DE L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
      call getMeshCoord(MD, coord, err)

! ANALYSE POUR ALLOCATION 
      MaxNbNeighbor = 1
      MinNbNeighbor = getMeshNbElement(MD,err) 

      do n = 1, nbGeoNode
         idum        = nodePtr(n+1) - nodePtr(n) 
         MaxNbNeighbor = MAX(MaxNbNeighbor, idum)
         MinNbNeighbor = MIN(MinNbNeighbor, idum)
      enddo 

! VERIFICATION 
      if(2*(MinNbPi/MinNbNeighbor + 1) >= nbSplPt)then 
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'P1DLinearFitting')
         return
      endif

! NOMBRE DE POINTS D'ECHANTILLONNAGE GLOBAUX ET LOCAUX
      m1      = 2*(MinNbPi/MinNbNeighbor + 1)*MinNbNeighbor
      m2      = 2*(MinNbPi/MaxNbNeighbor + 1)*MaxNbNeighbor
      MaxNbPi = MAX(m1,m2)

! ALLOCATION 
      allocate(GradGPi(3,2*MaxNbPi), stat=err)
      if(err==0) allocate(HesGPi(3,3,2*MaxNbPi), stat=err)
      if(err==0) allocate(Pi(3,2*MaxNbPi), stat=err)
      if(err==0) call newNI(NIG, SplPt, nbSplPt, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'P1SLinearFitting')
         return
      endif

! RECONSTRUCTION DES DERIVEES PREMIERES DE F
      do n = 1, nbGeoNode
! CONSTRUCTION DE L'ECHANTILLON
        Pi       = 0.0d0
        GradGPi  = 0.0d0
        FIND     = 0
        LIND     = 0

        nbNeighbor = nodePtr(n+1) - nodePtr(n)
        elNbPi     = 2*(MinNbPi/nbNeighbor + 1)

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! INTERVALLE DE REMPLISSAGE 
            FIND = LIND + 1
            LIND = LIND + elNbPi

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, ddum, err)

! INITIALISATION DE LA REGRESSION
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,G,err)

! RESTRICTION DU NOMBRES DE POINTS D'ECHANTILLONAGE
            call restrictNInbPoint(NIG, elNbPi, err)
            
! INTERPOLATION DES GRADIENTS DE G
            call evalBkNIGrad(NIG, Bk, err)

! POINTS D'ECHANTIONNAGE 
            call coord2CoordK
     &      (
     &      SplPt, elNbPi, elVert, Pi(:,FIND:LIND), err
     &      )

! EVALUATION DU GRADIENT DE F AU POINTS D'ECHANTILLONNGE LOCAUX
            call InterpBkNIGrad(NIG, G, GradGPi(:,FIND:LIND), err)
         enddo
         nbPi = LIND

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA Regression
         call RegressionInitialize(RD, 1, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES AU POINT Nj 
         do i = 1, 3
            call RegressionSolve
     &      (
     &      RD, GradGPi(i,:), coord(:,n), GradGk(i,n), err
     &      )
         enddo

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 
      enddo 

! ON PASSE LES FONCTIONS D'INTERPOLATIONS AU DEGRE 1
      call delNI(NIG,err)
      GPhiType = 'P1LAGR'
      
      if(err==0) call newNI(NIG, SplPt, nbSplPt, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'P1SLinearFitting')
         return
      endif


! RECONSTRUCTION DES DERIVEES SECONDES DE F
      do n = 1, nbGeoNode
! CONSTRUCTION DE L'ECHANTILLON
        Pi       = 0.0d0
        HesGPi   = 0.0d0
        FIND     = 0
        LIND     = 0

        nbNeighbor = nodePtr(n+1) - nodePtr(n)
        elNbPi     = 2*(MinNbPi/nbNeighbor + 1)

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! INTERVALLE DE REMPLISSAGE 
            FIND = LIND + 1
            LIND = LIND + elNbPi

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, ddum, err)

! RESTRICTION DU NOMBRES DE POINTS D'ECHANTILLONAGE
            call restrictNInbPoint(NIG, elNbPi, err)
            
! INTERPOLATION DES GRADIENTS DE G
            call evalBkNIGrad(NIG, Bk, err)            

! EVALUATION DU HESSIEN AUX POINTS D'ECHANTILLONNGE LOCAUX
            do i = 1, 3
! LES COEFFICIENTS D'INTERPOLATION
               do j = 1, elNbVert
                  k    = elVertInd(j)
                  G(j) = GradGk(i,k)
               enddo
               
! INTERPOLATION AU POINTS D'ECHANTILLONNGE LOCAUX
               call InterpBkNIGrad(NIG, G, HesGPi(i,:,FIND:LIND), err)          
            enddo

! POINTS D'ECHANTIONNAGE 
            call coord2CoordK
     &      (
     &      SplPt, elNbPi, elVert, Pi(:,FIND:LIND), err
     &      )

         enddo
         nbPi = LIND

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA REGRESSION
         call RegressionInitialize(RD, 1, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES SECONDES AU POINT Nj = coord(:,n) 
         do i = 1, 3
            do j = 1, 3
               call RegressionSolve
     &         (
     &         RD, HesGPi(i,j,:), coord(:,n), HesGk(i,j,n), err
     &         )
            enddo
         enddo

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 

! MOYENNE DES DERIVEES CROISEES
         do i = 1, 2
            do j = i+1, 3
               HesGk(i,j,n) = 0.5d0*(HesGk(i,j,n) + HesGk(j,i,n))
               HesGk(j,i,n) = HesGk(i,j,n)
            enddo
         enddo
      enddo 


! LISSAGE AVEC LE FILTRE CHAPEAU GENERALIE
      allocate(GradAvr(3,nbGeoNode), stat=err)
      if(err==0) allocate(HesAvr(3,3,nbGeoNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'DoubleLinearFitting')
         return
      endif
      
      do n = 1, nbGeoNode
! NOMBRE D'ELEMENT DANS LE PATCH
         nbNeighbor = nodePtr(n+1) - nodePtr(n)

! CALCUL DE LA MOYENNE
        GradAvr(:,n)  = 0.0d0
        HesAvr(:,:,n) = 0.0d0
        vol           = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            jac = ABS(Jacobian(elVert,err))
            vol = vol + jac
            
!  NOTE : C'EST UNE QUADRATURE A BRAS A UN POINT I.E. AU BARYCENTRE 
            do i = 1, elNbVert
               k = elVertInd(i)
               GradAvr(:,n)  = GradAvr(:,n)  + GradGk(:,k)*jac
               HesAvr(:,:,n) = HesAvr(:,:,n) + HesGk(:,:,k)*jac
            enddo
         enddo
         GradAvr(:,n)  = GradAvr(:,n)/(elNbVert*vol)
         HesAvr(:,:,n) = HesAvr(:,:,n)/(elNbVert*vol)
      enddo 
      GradGk = GradAvr
      HesGk  = HesAvr

      deallocate(GradAvr)
      deallocate(HesAvr)
      nullify(GradAvr)
      nullify(HesAvr)

! DESALLOCATION
      if(associated(HesGPi))    deallocate(HesGPi)
      if(associated(GradGPi))   deallocate(GradGPi)
      if(associated(Pi))        deallocate(Pi)
      call delNI(NIG,err)
      

! DESTRUCTION REFERENCES RESTANTES
      nullify(GradGPi)
      nullify(Pi)
      nullify(nodePtr)
      nullify(elList)
      nullify(coord)

      err = OK()
      return
      end subroutine DoubleLinearFitting
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine QuadraticFitting
     & (
     & QD, MD, ED, Var, SOL, GradGk, HesGk, err
     & )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err

! VARIABLES
      type(RegressionData)                      :: RD
      integer, dimension(MAXNBELDOF)            :: elVertInd
      integer, dimension(MAXNBELDOF)            :: elNumbr
      double precision, dimension(3,MAXNBELDOF) :: elVert
      
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()
      double precision, dimension(:,:), pointer :: coord        =>NULL()
      double precision, dimension(:), pointer   :: GPi          =>NULL()
      double precision, dimension(:,:), pointer :: Pi           =>NULL()

      character(len=16)                         :: GPhiType
      double precision, dimension(MAXNBELDOF)   :: G       
      type(NodalInterp)                         :: NIG

      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n

      integer                                   :: FIND
      integer                                   :: LIND

      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      integer                                   :: nbElement

      integer                                   :: nbPi
      integer                                   :: elNbPi

      integer                                   :: MinNbPi
      integer                                   :: MaxNbPi

      integer                                   :: MaxNbNeighbor
      integer                                   :: MinNbNeighbor

      logical, dimension(:), pointer            :: inPatch      =>NULL()
      integer, dimension(:), pointer            :: Patch        =>NULL()
      integer                                   :: PatchLength  
      integer                                   :: MaxPatchLength
      integer                                   :: MinPatchLength

      double precision, dimension(:,:), pointer :: GradAvr      =>NULL()
      double precision,dimension(:,:,:),pointer :: HesAvr       =>NULL()
      double precision                          :: jac
      double precision                          :: vol

      integer                                   :: idum
      integer                                   :: m1
      integer                                   :: m2
      double precision                          :: ddum

! INITIALISATION
      MinNbPi = getRegressionBaseDim(2)

! RECUPERATION DE DONNEES DE L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      nbElement = getMeshNbElement(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
      call getMeshCoord(MD, coord, err)

! ANALYSE POUR ALLOCATION 
      MaxNbNeighbor = 1
      MinNbNeighbor = getMeshNbElement(MD,err) 

      do n = 1, nbGeoNode
         idum          = nodePtr(n+1) - nodePtr(n) 
         MaxNbNeighbor = MAX(MaxNbNeighbor, idum)
         MinNbNeighbor = MIN(MinNbNeighbor, idum)
      enddo 

! C'EST TRES MAL ESTIME
      MaxPatchLength = elNbVert*MaxNbNeighbor*MaxNbNeighbor
      MaxPatchLength = MIN(MaxPatchLength, nbElement)
      MinPatchLength = 2

! VERIFICATION 
      if(2*(MinNbPi/MinPatchLength + 1) >= nbSplPt)then 
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'QuadraticFitting')
         return
      endif

! NOMBRE DE POINTS D'ECHANTILLONNAGE GLOBAUX ET LOCAUX
      m1      = 2*(MinNbPi/MinPatchLength + 1)*MinPatchLength
      m2      = 2*(MinNbPi/MaxPatchLength + 1)*MaxPatchLength
      MaxNbPi = MAX(m1,m2)

! ALLOCATION 
      allocate(GPi(2*MaxNbPi), stat=err)
      if(err==0) allocate(Pi(3,2*MaxNbPi), stat=err)
      if(err==0) allocate(inPatch(nbElement), stat=err)
      if(err==0) allocate(Patch(MaxPatchLength+10), stat=err)

      if(err==0) call newNI(NIG, SplPt, nbSplPt, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'QuadraticFitting')
         return
      endif

! RECONSTRUCTION DES DERIVEES DE G AVEC L'APPROXIMATION QUADRATIQUE
      do n = 1, nbGeoNode
! CONSTRUCTION DE LA PATCH AUGMENTEE
         inPatch = .false.

         PatchLength = nodePtr(n+1) - nodePtr(n)
         FIND = nodePtr(n)
         LIND = nodePtr(n+1) - 1

! PREMIERE COUCHE 
         Patch(1:PatchLength) = elList(FIND:LIND)

         do i = nodePtr(n), nodePtr(n+1) - 1
            e = elList(i)
            inPatch(e) = .true.
         enddo 

! SECONDE COUCHE
        if(PatchLength < 2*MinNbPi)then 
!          do i = nodePtr(n), nodePtr(n+1) - 1
            i = nodePtr(n) - 1
            do while(i < nodePtr(n+1)-1 .and. PatchLength < 2*MinNbPi)
               i = i + 1
               e = elList(i)
               call getMeshElVertInd(MD, e, elVertInd, err)

               do j = 1, elNbVert
                  k = elVertInd(j)
                  do l = nodePtr(k), nodePtr(k+1) - 1
                     e = elList(l)
                     if(.not. inPatch(e))then
                        inPatch(e)  = .true.
                        PatchLength = PatchLength + 1
                        Patch(PatchLength) = e
                     endif
                  enddo 
               enddo 
            enddo
!          enddo 
        endif

! CONSTRUCTION DE L'ECHANTILLON
        Pi   = 0.0d0
        GPi  = 0.0d0
        FIND = 0
        LIND = 0

        elNbPi = 2*(MinNbPi/PatchLength + 1)
        
        do l = 1, PatchLength
            e = Patch(l)
! INTERVALLE DE REMPLISSAGE 
            FIND = LIND + 1
            LIND = LIND + elNbPi

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)

! INITIALISATION DE LA REGRESSION
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,G,err)

! POINTS D'ECHANTIONNAGE 
            call coord2CoordK
     &      (
     &      SplPt, elNbPi, elVert, Pi(:,FIND:LIND), err
     &      )

! RESTRICTION DU NOMBRES DE POINTS D'ECHANTILLONAGE
            call restrictNInbPoint(NIG, elNbPi, err)
            
! EVALUATION DU GRADIENT DE F AU POINTS D'ECHANTILLONNGE LOCAUX
            call InterpNI(NIG, G, GPi(FIND:LIND), err)
         enddo
         nbPi = LIND

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA Regression
         call RegressionInitialize(RD, 2, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES AU POINT Nj = coord(:,n) AUX MOINDRES CARRES
         call RegressionSolve
     &   (
     &   RD, GPi, coord(:,n), ddum, GradGk(:,n), HesGk(:,:,n), err
     &   )

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 

! MOYENNE DES DERIVEES CROISEES
         do i = 1, 2
            do j = i+1, 3
               HesGk(i,j,n) = 0.5d0*(HesGk(i,j,n) + HesGk(j,i,n))
               HesGk(j,i,n) = HesGk(i,j,n)
            enddo
         enddo
      enddo 

! LISSAGE AVEC LE FILTRE CHAPEAU GENERALIE
      allocate(GradAvr(3,nbGeoNode), stat=err)
      if(err==0) allocate(HesAvr(3,3,nbGeoNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'QuadraticFitting')
         return
      endif
      
      do n = 1, nbGeoNode
! CONSTRUCTION DE LA PATCH AUGMENTEE
         PatchLength = nodePtr(n+1) - nodePtr(n)
         FIND = nodePtr(n)
         LIND = nodePtr(n+1) - 1

! PREMIERE COUCHE 
         Patch(1:PatchLength) = elList(FIND:LIND)

         do i = nodePtr(n), nodePtr(n+1) - 1
            e = elList(i)
         enddo 

! CALCUL DE LA MOYENNE
        GradAvr(:,n)  = 0.0d0
        HesAvr(:,:,n) = 0.0d0
        vol           = 0.0d0

        do l = 1, PatchLength
            e = Patch(l)
! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            jac = ABS(Jacobian(elVert,err))
            vol = vol + jac
            
            do i = 1, elNbVert
               k = elVertInd(i)
               GradAvr(:,n)  = GradAvr(:,n)  + GradGk(:,k)*jac
               HesAvr(:,:,n) = HesAvr(:,:,n) + HesGk(:,:,k)*jac
            enddo
         enddo
         GradAvr(:,n)  = GradAvr(:,n)/(elNbVert*vol)
         HesAvr(:,:,n) = HesAvr(:,:,n)/(elNbVert*vol)
      enddo 
      GradGk = GradAvr
      HesGk  = HesAvr

      deallocate(GradAvr)
      deallocate(HesAvr)
      nullify(GradAvr)
      nullify(HesAvr)

! DESALLOCATION
      if(associated(GPi))       deallocate(GPi)
      if(associated(Pi))        deallocate(Pi)
      if(associated(inPatch))   deallocate(inPatch)
      if(associated(Patch))     deallocate(Patch)
      
      call delNI(NIG,err)

! DESTRUCTION REFERENCES RESTANTES
      nullify(GPi)
      nullify(Pi)
      nullify(inPatch)
      nullify(Patch)
      nullify(nodePtr)
      nullify(elList)
      nullify(coord)

      err = OK()
      return
      end subroutine QuadraticFitting
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MarchandiseRemacle
     & (
     & QD, MD, ED, Var, SOL, GradGk, HesGk, err
     & )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err

! VARIABLES
      type(RegressionData)                      :: RD
      double precision, dimension(10)           :: FGradFHesF 
      integer, dimension(MAXNBELDOF)            :: elVertInd
      integer, dimension(MAXNBELDOF)            :: elNumbr
      double precision, dimension(3,MAXNBELDOF) :: elVert
      
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()
      double precision, dimension(:,:), pointer :: coord        =>NULL()
      double precision, dimension(:), pointer   :: GPi          =>NULL()
      double precision, dimension(:,:), pointer :: Pi           =>NULL()

      character(len=16)                         :: GPhiType
      double precision, dimension(MAXNBELDOF)   :: G
      type(NodalInterp)                         :: NIG

      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n

      integer                                   :: FIND
      integer                                   :: LIND

      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      integer                                   :: nbElement

      integer                                   :: nbPi
      integer                                   :: elNbPi

      integer                                   :: MinNbPi
      integer                                   :: MaxNbPi

      integer                                   :: MaxNbNeighbor
      integer                                   :: MinNbNeighbor

      logical, dimension(:), pointer            :: inPatch      =>NULL()
      integer, dimension(:), pointer            :: Patch        =>NULL()
      integer                                   :: PatchLength  
      integer                                   :: MaxPatchLength
      integer                                   :: MinPatchLength

      double precision, dimension(:,:), pointer :: GradAvr      =>NULL()
      double precision,dimension(:,:,:),pointer :: HesAvr       =>NULL()
      double precision                          :: jac
      double precision                          :: vol

      integer                                   :: idum
      integer                                   :: m1
      integer                                   :: m2

! INITIALISATION
      MinNbPi = getRegressionBaseDim(2)

! RECUPERATION DE DONNEES DE L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      nbElement = getMeshNbElement(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
      call getMeshCoord(MD, coord, err)

! ANALYSE POUR ALLOCATION 
      MaxNbNeighbor = 1
      MinNbNeighbor = getMeshNbElement(MD,err)  

      do n = 1, nbGeoNode
         idum          = nodePtr(n+1) - nodePtr(n) 
         MaxNbNeighbor = MAX(MaxNbNeighbor, idum)
         MinNbNeighbor = MIN(MinNbNeighbor, idum)
      enddo 

! C'EST TRES MAL ESTIME
      MaxPatchLength = elNbVert*MaxNbNeighbor*MaxNbNeighbor
      MaxPatchLength = MIN(MaxPatchLength, nbElement)
      MinPatchLength = 2

! VERIFICATION 
      if(2*(MinNbPi/MinPatchLength + 1) >= nbSplPt)then 
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'MarchandiseRemacle')
         return
      endif

! NOMBRE DE POINTS D'ECHANTILLONNAGE GLOBAUX ET LOCAUX
      m1      = 2*(MinNbPi/MinPatchLength + 1)*MinPatchLength
      m2      = 2*(MinNbPi/MaxPatchLength + 1)*MaxPatchLength
      MaxNbPi = MAX(m1,m2)

! ALLOCATION 
      allocate(GPi(2*MaxNbPi), stat=err)
      if(err==0) allocate(Pi(3,2*MaxNbPi), stat=err)
      if(err==0) allocate(inPatch(nbElement), stat=err)
      if(err==0) allocate(Patch(MaxPatchLength+10), stat=err)
      
      if(err==0) call newNI(NIG, SplPt, nbSplPt, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MarchandiseRemacle')
         return
      endif

! RECONSTRUCTION DES DERIVEES DE G AVEC L'APPROXIMATION QUADRATIQUE
      do n = 1, nbGeoNode
! CONSTRUCTION DE LA PATCH AUGMENTEE
         inPatch = .false.

         PatchLength = nodePtr(n+1) - nodePtr(n)
         FIND = nodePtr(n)
         LIND = nodePtr(n+1) - 1

! PREMIERE COUCHE 
         Patch(1:PatchLength) = elList(FIND:LIND)

         do i = nodePtr(n), nodePtr(n+1) - 1
            e = elList(i)
            inPatch(e) = .true.
         enddo 

! SECONDE COUCHE
        if(PatchLength < 2*MinNbPi)then
!          do i = nodePtr(n), nodePtr(n+1) - 1
            i = nodePtr(n) - 1
            do while(i < nodePtr(n+1)-1 .and. PatchLength < 2*MinNbPi)
               i = i + 1
               e = elList(i)
               call getMeshElVertInd(MD, e, elVertInd, err)

               do j = 1, elNbVert
                  k = elVertInd(j)
                  do l = nodePtr(k), nodePtr(k+1) - 1
                     e = elList(l)
                     if(.not. inPatch(e))then
                        inPatch(e)  = .true.
                        PatchLength = PatchLength + 1
                        Patch(PatchLength) = e
                     endif
                  enddo 
               enddo 
            enddo
!          enddo 
        endif

! CONSTRUCTION DE L'ECHANTILLON
        Pi   = 0.0d0
        GPi  = 0.0d0
        FIND = 0
        LIND = 0

        elNbPi = 2*(MinNbPi/PatchLength + 1)

        do l = 1, PatchLength
            e = Patch(l)
! INTERVALLE DE REMPLISSAGE 
            FIND = LIND + 1
            LIND = LIND + elNbPi

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)

! INITIALISATION DE LA REGRESSION
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,G,err)

! POINTS D'ECHANTIONNAGE 
            call coord2CoordK
     &      (
     &      SplPt, elNbPi, elVert, Pi(:,FIND:LIND), err
     &      )

            do i = FIND, LIND
               Pi(:,i) = Pi(:,i) - coord(:,n)
            enddo 

! RESTRICTION DU NOMBRES DE POINTS D'ECHANTILLONAGE
            call restrictNInbPoint(NIG, elNbPi, err)
            
! EVALUATION DU GRADIENT DE F AU POINTS D'ECHANTILLONNGE LOCAUX
            call InterpNI(NIG, G, GPi(FIND:LIND), err)
            
         enddo
         nbPi = LIND

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA Regression
         call RegressionInitialize(RD, 2, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES AU POINT Nj = coord(:,n) AUX MOINDRES CARRES
         call RegressionSolve(RD, GPi, FGradFHesF, err)

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 

! EVALUATION DU GRADIENT ET DU HESSIEN
         GradGk(1,n)  = FGradFHesF(2)
         GradGk(2,n)  = FGradFHesF(3)
         GradGk(3,n)  = FGradFHesF(4)

         HesGk(1,1,n) = FGradFHesF(5)
         HesGk(2,2,n) = FGradFHesF(6)
         HesGk(3,3,n) = FGradFHesF(7)
         HesGk(1,2,n) = FGradFHesF(8)
         HesGk(1,3,n) = FGradFHesF(9)
         HesGk(2,3,n) = FGradFHesF(10)
         HesGk(2,1,n) = FGradFHesF(8)
         HesGk(3,1,n) = FGradFHesF(9)
         HesGk(3,2,n) = FGradFHesF(10)
      enddo 

! LISSAGE AVEC LE FILTRE CHAPEAU GENERALIE
      allocate(GradAvr(3,nbGeoNode), stat=err)
      if(err==0) allocate(HesAvr(3,3,nbGeoNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MarchandiseRemacle')
         return
      endif
      
      do n = 1, nbGeoNode
! CONSTRUCTION DE LA PATCH AUGMENTEE
         PatchLength = nodePtr(n+1) - nodePtr(n)
         FIND = nodePtr(n)
         LIND = nodePtr(n+1) - 1

! PREMIERE COUCHE 
         Patch(1:PatchLength) = elList(FIND:LIND)

         do i = nodePtr(n), nodePtr(n+1) - 1
            e = elList(i)
         enddo 

! CALCUL DE LA MOYENNE
        GradAvr(:,n)  = 0.0d0
        HesAvr(:,:,n) = 0.0d0
        vol           = 0.0d0

        do l = 1, PatchLength
            e = Patch(l)
! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            jac = ABS(Jacobian(elVert,err))
            vol = vol + jac
            
            do i = 1, elNbVert
               k = elVertInd(i)
               GradAvr(:,n)  = GradAvr(:,n)  + GradGk(:,k)*jac
               HesAvr(:,:,n) = HesAvr(:,:,n) + HesGk(:,:,k)*jac
            enddo
         enddo
         GradAvr(:,n)  = GradAvr(:,n)/(elNbVert*vol)
         HesAvr(:,:,n) = HesAvr(:,:,n)/(elNbVert*vol)
      enddo 
      GradGk = GradAvr
      HesGk  = HesAvr

      deallocate(GradAvr)
      deallocate(HesAvr)
      nullify(GradAvr)
      nullify(HesAvr)

! DESALLOCATION
      if(associated(GPi))       deallocate(GPi)
      if(associated(Pi))        deallocate(Pi)
      if(associated(inPatch))   deallocate(inPatch)
      if(associated(Patch))     deallocate(Patch)

      call delNI(NIG,err)

! DESTRUCTION REFERENCES RESTANTES
      nullify(GPi)
      nullify(Pi)
      nullify(inPatch)
      nullify(Patch)
      nullify(nodePtr)
      nullify(elList)
      nullify(coord)

      err = OK()
      return
      end subroutine MarchandiseRemacle
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DoubleL2Projection
     & (
     & QD, MD, ED, Var ,SOL, GradGk, HesGk, err
     & )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      character(len=*),intent(in)                     :: Var
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:,:), intent(out)   :: GradGk
      double precision, dimension(:,:,:), intent(out) :: HesGk
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: n
      integer                                   :: k
      integer                                   :: l
      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: nbQuad3D

      integer                                   :: elNbVert
!       integer, dimension(MAXNBELDOF)            :: elVertInd
!       integer, dimension(MAXNBELDOF)            :: elNumbr
!       double precision, dimension(3,MAXNBELDOF) :: elVert
      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      integer, dimension(:), pointer            :: elNumbr      =>NULL()
      double precision, dimension(:,:), pointer :: elVert       =>NULL()
      integer                                   :: nbGeoNode
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()

      integer                                     :: ELDOF
      type(NodalInterp)                           :: NIG
      character(len=16)                           :: GPhiType
      double precision, dimension(:), pointer     :: G          =>NULL()
      double precision, dimension(:,:,:), pointer :: BkGradPhiG =>NULL()

      double precision, dimension(:,:), pointer :: GradAvr      =>NULL()
      double precision,dimension(:,:,:),pointer :: HesAvr       =>NULL()
      integer                                   :: nbNeighbor

      double precision, dimension(:,:), pointer :: Quad3D       =>NULL()
      double precision, dimension(:), pointer   :: Weight       =>NULL()
      double precision                          :: jac

      integer                                   :: idum
      double precision                          :: elVol
      double precision                          :: Vol

      double precision, dimension(:,:), pointer :: GradG        =>NULL()
      double precision, dimension(:,:,:),pointer:: HesG         =>NULL()
      double precision, dimension(3,3)          :: Bk

! RECCUPERATION DE DONNEES SU L'ELEMENT DE REFERENCE  
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)
      ELDOF    = getVarNBELDOF(ED,'',err)

! CONNECTION A LA TABLE DES POINT DE Quad3D
      call getQuadPoint(QD, 3, Quad3D, err)
      call getQuadWeight(QD, 3, Weight, err)
      nbQuad3D = getQuadNbPoint(QD, 3, err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
! ALLOCATION
      allocate(elVertInd(elNbVert), stat=err)
      if(err==0) allocate(elVert(3,elNbVert), stat=err)
      if(err==0) allocate(elNumbr(ELDOF), stat=err)
      if(err==0) allocate(G(ELDOF), stat=err)
      if(err==0) allocate(GradG(3,nbQuad3D), stat=err)
      if(err==0) allocate(HesG(3,3,nbQuad3D), stat=err)

      
      if(err == 0) call newNI(NIG, Quad3D, nbQuad3D, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DoubleL2Projection')
         return
      endif

! RECONSTRUCTION DES DERIVEES PREMIERES DE F
      GradGk = 0.0d0
      do n = 1, nbGeoNode
        Vol   = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)
! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, jac, err)

! INITIALISATION DE LA PROJECTION
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,G,err)
            
! INTERPOLATION DES GRADIENTS DE G
            call evalBkNIGrad(NIG, Bk, err)                 

! INTERPOLATION 
            call InterpBkNIGrad(NIG, G, GradG, err)

! INTEGRATION PONDEREE
            do k = 1, nbQuad3D
               elVol   = Weight(k)*abs(Jac)
               Vol     = Vol + elVol
               GradGk(:,n) = GradGk(:,n) + elVol*GradG(:,k)
            enddo
         enddo
         GradGk(:,n) = GradGk(:,n)/Vol
      enddo 

! ON PASSE LES FONCTIONS D'INTERPOLATIONS AU DEGRE 1
      call delNI(NIG,err)

      GPhiType = 'P1LAGR'

      call newNI(NIG, Quad3D, nbQuad3D, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'DoubleL2Projection')
         return
      endif


! RECONSTRUCTION DES DERIVEES SECONDES DE F
      HesGk = 0.0d0
      do n = 1, nbGeoNode
        Vol    = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, jac, err)
            
! INTERPOLATION DES GRADIENTS DE G
            call evalBkNIGrad(NIG, Bk, err)            

! INITIALISATION DE LA PROJECTION
! LES COEFFICIENTS D'INTERPOLATION
            do i = 1, 3
               do j = 1, elNbVert
                  k = elVertInd(j)
                  G(j) = GradGk(i,k)
               enddo

! INTERPOLATION DE D2FDXij
               call InterpBkNIGrad(NIG, G, HesG(i,:,:), err)
            enddo

! INTEGRATION PONDEREE
            do k = 1, nbQuad3D
               elVol   = Weight(k)*abs(Jac)
               Vol     = Vol + elVol
               HesGk(:,:,n) = HesGk(:,:,n) + elVol*HesG(:,:,k)
            enddo
         enddo
         HesGk(:,:,n) = HesGk(:,:,n)/Vol

! MOYENNE DES DERIVEES CROISEES
         do i = 1, 2
            do j = i+1, 3
               HesGk(i,j,n) = 0.5d0*(HesGk(i,j,n) + HesGk(j,i,n))
               HesGk(j,i,n) = HesGk(i,j,n)
            enddo
         enddo
      enddo 


! LISSAGE AVEC LE FILTRE CHAPEAU GENERALIE
      allocate(GradAvr(3,nbGeoNode), stat=err)
      if(err==0) allocate(HesAvr(3,3,nbGeoNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'DoubleL2Projection')
         return
      endif
      
      do n = 1, nbGeoNode
! NOMBRE D'ELEMENT DANS LE PATCH
         nbNeighbor = nodePtr(n+1) - nodePtr(n)

! CALCUL DE LA MOYENNE
        GradAvr(:,n)  = 0.0d0
        HesAvr(:,:,n) = 0.0d0
        vol           = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            jac = ABS(Jacobian(elVert,err))
            vol = vol + jac
            
            do i = 1, elNbVert
               k = elVertInd(i)
               GradAvr(:,n)  = GradAvr(:,n)  + GradGk(:,k)*jac
               HesAvr(:,:,n) = HesAvr(:,:,n) + HesGk(:,:,k)*jac
            enddo
         enddo
         GradAvr(:,n)  = GradAvr(:,n)/(elNbVert*vol)
         HesAvr(:,:,n) = HesAvr(:,:,n)/(elNbVert*vol)
      enddo 
      GradGk = GradAvr
      HesGk  = HesAvr

      deallocate(GradAvr)
      deallocate(HesAvr)
      nullify(GradAvr)
      nullify(HesAvr)

! DESALLOCATION
      if(associated(elVertInd)) deallocate(elVertInd)
      if(associated(elNumbr))   deallocate(elNumbr)
      if(associated(elVert))    deallocate(elVert)
      if(associated(G))         deallocate(G)
      if(associated(GradG))     deallocate(GradG)
      if(associated(HesG))      deallocate(HesG)

      call delNI(NIG,err)

! DESTRUCTION REFERENCES RESTANTES
      nullify(elVertInd)
      nullify(elNumbr)
      nullify(elVert)
      nullify(G)
      nullify(GradG)
      nullify(HesG)
      nullify(Quad3D)
      nullify(Weight)
      nullify(nodePtr)
      nullify(elList)

      err = OK()
      return
      end subroutine DoubleL2Projection

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine LinearRegression(MD,ED,G,SP,Gk,err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: G
      double precision, dimension(:,:), intent(in)    :: SP
      double precision, dimension(:), intent(out)     :: Gk
      integer, intent(out)                            :: err

! PARAMETRE
      integer, parameter                              :: deg = 1
! VARIABLES
      type(RegressionData)                      :: RD
      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      double precision, dimension(:,:), pointer :: elVert       =>NULL()
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()
      double precision, dimension(:,:), pointer :: coord        =>NULL()
      double precision, dimension(:), pointer   :: GPi          =>NULL()
      double precision, dimension(:,:), pointer :: Pi           =>NULL()

      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n

      integer                                   :: FIND
      integer                                   :: LIND

      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      integer                                   :: nbElement
      integer                                   :: nbPi

      integer                                   :: MinNbPi
      integer                                   :: MaxNbPi

      integer                                   :: MaxNbNeighbor
      integer                                   :: MinNbNeighbor

      logical, dimension(:), pointer            :: inPatch      =>NULL()
      integer, dimension(:), pointer            :: Patch        =>NULL()
      integer                                   :: PatchLength  
      integer                                   :: MaxPatchLength
      integer                                   :: MinPatchLength

      integer                                   :: idum
      integer                                   :: m1
      integer                                   :: m2


! INITIALISATION
      MinNbPi = getRegressionBaseDim(deg)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      nbElement = getMeshNbElement(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
      call getMeshCoord(MD, coord, err)

      elNbVert = getElNbVert(ED,err)

! ANALYSE POUR ALLOCATION 
      MaxNbNeighbor = 1
      MinNbNeighbor = getMeshNbElement(MD,err) 
 

      do n = 1, nbGeoNode
         idum          = nodePtr(n+1) - nodePtr(n) 
         MaxNbNeighbor = MAX(MaxNbNeighbor, idum)
         MinNbNeighbor = MIN(MinNbNeighbor, idum)
      enddo 

! C'EST TRES MAL ESTIME
      MaxPatchLength = elNbVert*MaxNbNeighbor*MaxNbNeighbor
      MaxPatchLength = MIN(MaxPatchLength, nbElement)
      MinPatchLength = 2

! NOMBRE DE POINTS D'ECHANTILLONNAGE GLOBAUX ET LOCAUX
      m1      = 2*(MinNbPi/MinPatchLength + 1)*MinPatchLength
      m2      = 2*(MinNbPi/MaxPatchLength + 1)*MaxPatchLength
      MaxNbPi = MAX(m1,m2)

! ALLOCATION 
      allocate(GPi(2*MaxNbPi), stat=err)
      if(err==0) allocate(Pi(3,2*MaxNbPi), stat=err)
      if(err==0) allocate(inPatch(nbElement), stat=err)
      if(err==0) allocate(Patch(MaxPatchLength+10), stat=err)
      if(err==0) allocate(elVert(3,elNbVert), stat=err)
      if(err==0) allocate(elVertInd(elNbVert), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'LinearRegression')
         return
      endif
      
      inPatch = .false.
! RECONSTRUCTION DES DERIVEES DE G AVEC L'APPROXIMATION QUADRATIQUE
      do n = 1, nbGeoNode
! CONSTRUCTION DE LA PATCH AUGMENTEE
         PatchLength = nodePtr(n+1) - nodePtr(n)
         FIND = nodePtr(n)
         LIND = nodePtr(n+1) - 1

! PREMIERE COUCHE 
         Patch(1:PatchLength) = elList(FIND:LIND)

         do i = nodePtr(n), nodePtr(n+1) - 1
            e = elList(i)
            inPatch(e) = .true.
         enddo 

! SECONDE COUCHE
        if(PatchLength < 2*MinNbPi+3)then
!          do i = nodePtr(n), nodePtr(n+1) - 1
            i = nodePtr(n) - 1
            do while(i < nodePtr(n+1)-1 .and. PatchLength < 2*MinNbPi+3)
               i = i + 1
               e = elList(i)
               call getMeshElVertInd(MD, e, elVertInd, err)

               do j = 1, elNbVert
                  k = elVertInd(j)
                  do l = nodePtr(k), nodePtr(k+1) - 1
                     e = elList(l)
                     if(.not. inPatch(e))then
                        inPatch(e)  = .true.
                        PatchLength = PatchLength + 1
                        Patch(PatchLength) = e
                     endif
                  enddo 
               enddo 
            enddo
!          enddo 
        endif

! CONSTRUCTION DE L'ECHANTILLON
        Pi   = 0.0d0
        GPi  = 0.0d0
        FIND = 0
        LIND = 0


         do l = 1, PatchLength
            e          = Patch(l)
            inPatch(e) = .false.
! POINTS D'ECHANTIONNAGE 
            Pi(:,l) = SP(:,e)
            GPi(l)  = G(e)
         enddo
         nbPi = PatchLength

! INITIALISATION DU SYSTEME DES MOINDRES CARRES POUR LA Regression
         call RegressionInitialize(RD, deg, Pi, nbPi, err)
         if(err /= 0) return

! RECONSTRUCTION DES DERIVEES AU POINT Nj = coord(:,n) AUX MOINDRES CARRES
         call RegressionSolve(RD, GPi, coord(:,n), Gk(n), err)
         if(err /= 0) return

! FINALISATION DE LA Regression AUX MOINDRES CARRES
         call RegressionFinalize(RD,err) 
         if(err /= 0) return
      enddo 


! DESALLOCATION
      if(associated(GPi))       deallocate(GPi)
      if(associated(Pi))        deallocate(Pi)
      if(associated(inPatch))   deallocate(inPatch)
      if(associated(Patch))     deallocate(Patch)
      if(associated(elVertInd)) deallocate(elVertInd)
      if(associated(elVert) )   deallocate(elVert)


! DESTRUCTION REFERENCES RESTANTES
      nullify(GPi)
      nullify(Pi)
      nullify(inPatch)
      nullify(Patch)
      nullify(nodePtr)
      nullify(elList)
      nullify(coord)
      nullify(elVertInd)
      nullify(elVert)

      err = OK()
      return
      end subroutine LinearRegression
!======================================================================!
!                                                                      !
!======================================================================!
      end module DerivativeRecoveryMod