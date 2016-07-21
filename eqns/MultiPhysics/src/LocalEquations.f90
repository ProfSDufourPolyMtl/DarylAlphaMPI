      module LocalEquationsMod
      use FluidDynResiduMod
      use HeatResiduMod
      use TransportResiduMod
      use ElectroMagResiduMod 
      use ViscoelResiduMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use ElementMod
      use UserDefineMod
      use PorousMediaResiduMod
      
      implicit none
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
! EQUATION DE NAVIER-STOKES                                            !
!======================================================================!  
      subroutine NavierStokes
     &  (
     &   RW, ED, U, dUdt, PhiU, BkGradPhiU, nbPhiU,  Uk, dUkDt, GradUk, 
     &   GammaUk, P, PhiP, BkGradPhiP, nbPhiP, BkPsiH, BkCurlPsiH, 
     &   nbPsiH, Hk, CurlHk, FDmuk, dFDmuk, FDnuTk, dFDnuTk, FDrhok,  
     &   EMmuk, EMrhok, dEMrhok, convectionU, unsteady, Cj, time,
     &   Boussinesq, Tk, PhiT, nbPhiT, BRefTemp, FDalphak, Tijk,  
     &   GradTijk, dk, ExtForce, Forcek, DForcek, gravity, Gravityk, 
     &   centrifugal, CapForce, CapForcek, nbCap, coriolis, lorentz, 
     &   ViscoElastic, isDVESS,  Adim, DVESSParam, nbQuad, Quad, Weight,  
     &   jac, elDim, buildmat, diff, elMat, elRHS, err
     &   )
      implicit none
! ARGUMENTS
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: dUkdt
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:), intent(in)    :: PhiP
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:,:), intent(in)  :: BkPsiH
      double precision, dimension(:,:,:), intent(in)  :: BkCurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, dimension(:), intent(in)      :: FDnuTk
      double precision, dimension(:,:), intent(in)    :: dFDnuTk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok  
      logical, intent(in)                             :: convectionU
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: Boussinesq      
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:), intent(in)      :: Tk
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, intent(in)                    :: BRefTemp
      double precision, dimension(:), intent(in)      :: FDalphak
      double precision, dimension(:,:,:), intent(in)  :: Tijk 
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, dimension(:,:,:), intent(in)  :: dk 
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      logical, intent(in)                             :: gravity 
      double precision, dimension(:,:), intent(in)    :: Gravityk
      logical, intent(in)                             :: centrifugal
      logical, intent(in)                             :: CapForce
      double precision, dimension(:,:,:), intent(in)  :: CapForcek
      integer, intent(in)                             :: nbCap
      logical, intent(in)                             :: coriolis
      logical, intent(in)                             :: lorentz 
      logical, intent(in)                             :: ViscoElastic
      logical, intent(in)                             :: isDVESS
      double precision, dimension(:), intent(in)      :: Adim
      double precision, intent(in)                    :: DVESSParam
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:,:), intent(in)    :: Quad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 
      
! VARIABLES
      double precision, dimension(3)            :: Omega    
      integer                                   :: i
      
! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE NAVIER-Stokes
! LE TERME TRANSITOIRE
      if(unsteady) then
         call FDTimeMassU
     &   (
     &   RW, ED, dUdt, PhiU, nbPhiU, Cj, FDrhok, Adim(1), nbQuad, 
     &   Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
      endif

! LE TERME DE CONVECTION 
      if(convectionU)then
         call FDConvectionU
     &   (
     &   RW, ED, U, PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, FDrhok,  
     &   Adim(2), nbQuad, Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
      endif

! LE TERME VISQUEUX
      call FDViscous
     &  (
     &  RW, ED, U, PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, GammaUk, 
     &  FDrhok, FDmuk, dFDmuk, FDnuTk, dFDnuTk, Adim(3), Adim(4), 
     &  nbQuad, Weight, jac, buildmat, diff, elMat, elRHS, err
     &  )
     
! LE TERME DE PRESSION ET DE CONTINUITE
      call FDPressCont
     &  (
     &  RW, ED, U, PhiU, BkGradPhiU, nbPhiU, P, PhiP, nbPhiP, Adim(5), 
     &  Adim(12), nbQuad, Weight, jac, buildmat, diff, elMat, elRHS, err
     &  )

! LA VISCOELASTICITE 
      if(isDVESS)then

        call FDViscoelasticDVESS
     &  (
     &  RW, ED, U, PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, GammaUk,  
     &  nbQuad, weight, jac, DVESSParam, dk, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      endif 

      if(ViscoElastic)then

        call FDViscousViscoelastic
     &  (
     &  RW, Tijk, GradTijk, U, PhiU, BkGradPhiU, nbPhiU, Uk, GradUk,  
     &  GammaUk, Adim(3), nbQuad, weight, jac, buildMat, diff, 
     &  elMat, elRHS, err
     &  )

      endif

! LE TERME DE FORCE
! FORCE GRAVITATIONNELLE
      if(gravity)then
         call FDGravity
     &   (
     &   RW, ED, PhiU, nbPhiU, Gravityk, FDrhok, Adim(6), nbQuad, 
     &   Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
     
! APPROXIMATION DE BOUSSINESQ
         if(Boussinesq)then
                call FDBoussinesq
     &     (
     &     RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, Gravityk, Tk, BRefTemp, 
     &     FDrhok, FDalphak, Adim(29), nbQuad, Weight, jac, buildmat, 
     &     diff, elMat, elRHS, err
     &     )
         endif  
      endif
      
! FORCE CENTRIFUGE
      if(centrifugal)then
         call FDCentrifugal
     &  (
     &  RW, ED, PhiU, nbPhiU, Omega, FDrhok, Adim(7), nbQuad, Quad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      endif
      
! LA FORCE DE CORIOLIS
      if(coriolis)then
         Omega = AngularVelocity(time)
         call FDCoriolis
     &   (
     &   RW, ED, U, PhiU, nbPhiU, Omega, FDrhok, Adim(8), nbQuad, 
     &   Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
      endif
      
! FORCE CAPILLAIRE
      if(CapForce)then
         do i = 1, nbCap
            call FDCapillaryForce
     &      (
     &      RW, ED, PhiU, nbPhiU, CapForcek(:,:,i), Adim(9), nbQuad, 
     &      Weight, jac, buildmat, diff, elMat, elRHS, err
     &      )
         enddo
      endif
      
! FORCE DE LORENTZ
      if(lorentz)then
         call FDLorentz
     &   (
     &   RW, ED, PhiU, nbPhiU, BkPsiH, BkCurlPsiH, nbPsiH, Hk, CurlHk,  
     &   EMmuk, Adim(10), nbQuad, weight, jac, buildMat, diff, elMat, 
     &   elRHS, err
     &   )
      endif

! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      if(ExtForce)then
         call FDForce
     &   (
     &   RW, ED, PhiU, nbPhiU, Forcek, DForcek, Adim(11), nbQuad, 
     &   Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
      endif

      err = OK()
      return
      end subroutine NavierStokes  
!======================================================================!
! EQUATION DE LA VISCOELASTICITE                                       !
!======================================================================!  
      subroutine Viscoelastic 
     &   (
     &   RW, ED, Tij, dTijdt, FaceDDL, PhiTij, PhiTij2D, inflowFace, 
     &   BkGradPhiTij, nbPhiTij, Tijk, dTijkdt, GradTijk, PhiU, 
     &   BkGradPhiU, nbPhiU, Uk, GradUk, FaceUk, UNI, unsteady, Cj,  
     &   time, Forcek, SUPG, DG, Adim, lambda,  
     &   lambda2D, eta, eps, alpha, nbQuad, Weight, jac, elDim, 
     &   elNbFace, FaceNormal, nbQuad2D, Weight2D, FaceJac2D, buildmat, 
     &   diff, elMat, elRHS, model, stabLC, stabLCParam, err
     &   )
      implicit none
! ARGUMENTS
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: dTijdt
      double precision, dimension(:,:,:,:), intent(in):: FaceDDL
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: PhiTij2D
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:), intent(in)  :: Tijk 
      double precision, dimension(:,:,:), intent(in)  :: dTijkdt
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      double precision, dimension(:,:,:), intent(in)  :: Forcek
!       double precision, dimension(:,:), intent(in)    :: DForcek
      logical, intent(in)                             :: SUPG
      logical, intent(in)                             :: DG 
      double precision, dimension(:), intent(in)      :: Adim
      double precision, dimension(:), intent(in)      :: lambda 
      double precision, dimension(:,:), intent(in)    :: lambda2D
      double precision, dimension(:), intent(in)      :: eta 
      double precision, dimension(:), intent(in)      :: eps 
      double precision, dimension(:), intent(in)      :: alpha 
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      character(len=*), intent(in)                    :: model
      logical, intent(in)                             :: stabLC
      double precision, intent(in)                    :: stabLCParam
      integer, intent(out)                            :: err   

      integer                                         :: j,i
      integer                                         :: n 
      character(len=16)                               :: buffer

! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady)then 
        call VETimeMassTau
     &  (
     &  RW, ED, dTijdt, PhiTij, nbPhiTij, Cj, Adim(30), lambda, nbQuad, 
     &  weight, jac,buildMat, diff, elMat, elRHS, DG, err
     &  )
         
        if(SUPG)then
          call VESUPGTimeMassTau
     &    (
     &    RW, ED, PhiU, nbPhiU, dTijdt, PhiTij, BkGradPhiTij, nbPhiTij, 
     &    Uk, dTijkdt, Cj, Adim(30), lambda, nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
        endif         
      endif

! LE TERME DE CONVECTION
      call VEConvecTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &  GradTijk, Adim(31), lambda, nbQuad, weight, jac, buildMat, diff, 
     &  elMat, elRHS, DG, err
     &  )
     
      if(SUPG)then
        call VESUPGConvecTau
     &  (
     &  RW, ED, PhiU, nbPhiU, UNI, Tij, BkGradPhiTij, nbPhiTij, Uk,  
     &  GradTijk, Adim(31), lambda, nbQuad, weight, jac, elDim,  
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )
      endif

! LE FLUX NUMERIQUE
      if(DG)then
        call VENumFluxTij
     &  (
     &  RW, ED, Tij, FaceDDL, PhiTij2D, nbPhiTij, FaceUk, inflowFace,   
     &  Adim(31), lambda2D, elNbFace, FaceNormal, nbQuad2D, weight2D,  
     &  FaceJac2D, elMat, elRHS, err
     &  )
      endif

! LE TERME SOURCE OU DE FORCE EXTERNE
      call VEForce
     &  (
     &  RW, ED, PhiTij, nbPhiTij, Forcek, Adim(34), nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
     
      if(SUPG)then 
        call VESUPGForce
     &    (
     &    RW, ED, PhiTij, BkGradPhiTij, nbPhiTij, PhiU, nbPhiU, Uk, 
     &    Forcek, Adim(34), nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
      endif  

! LE TERME DE MASSE
      call VEMassTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, GradUk, Tij, PhiTij, BkGradPhiTij, 
     &  nbPhiTij, GradTijk, Adim(32), lambda, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )

      if(SUPG)then
        call VESUPGMassTau
     &    (
     &    RW, ED, PhiU, nbPhiU, Uk, GradUk, Tij, PhiTij, BkGradPhiTij, 
     &    nbPhiTij, GradTijk, Adim(32), lambda, nbQuad, weight, jac, 
     &    elDim, buildMat, diff, elMat, elRHS, DG, err
     &    )
      endif        

! LE MODELE 
      buffer = model 
      if(trim(model)=='MAXWELL') buffer = 'OLDROYD-B' 

      select case (trim(buffer))
        case('OLDROYD-B')
          call VEOldroyldBTau
     &    (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &  GradTijk, Adim(33), lambda, nbQuad, weight, jac, buildMat, diff, 
     &  elMat, elRHS, DG, err
     &    )
      
          if(SUPG)then
            call VESUPGOldroyldBTau
     &      (
     &    RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &    GradTijk, Adim(33), lambda, nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
          endif
   
        case('PHAN-TIEN-TANNER')
          call VEPTTTau
     &    (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, BkGradPhiTij, 
     &  nbPhiTij, GradTijk, Adim(33), Adim(41), lambda, eps, eta, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &    )

          if(SUPG)then
            call VESUPGPTTTau
     &      (
     &    RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, BkGradPhiTij, 
     &    nbPhiTij, GradTijk, Adim(33), Adim(41), lambda, eps, eta, 
     &    nbQuad, weight, jac, elDim, buildMat, diff, elMat, elRHS, DG, 
     &    err
     &      )
          endif
         
        case('GIESEKUS')
! PARTIE Tij*Tij
          call VEGiesekusTau
     &    (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, BkGradPhiTij, 
     &  nbPhiTij, GradTijk, Adim(33), Adim(41), lambda, alpha, eta, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &    )
          if(SUPG)then
            call VESUPGGiesekusTau
     &      (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, BkGradPhiTij, 
     &  nbPhiTij, GradTijk, Adim(33), Adim(41), lambda, alpha, eta, 
     &  nbQuad, weight, jac, elDim, buildMat, diff, elMat, elRHS, DG, 
     &  err
     &      )
          endif

! PARTIE Tij
          call VEOldroyldBTau
     &    (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &  GradTijk, Adim(33), lambda, nbQuad, weight, jac, buildMat, diff, 
     &  elMat, elRHS, DG, err
     &    )
      
          if(SUPG)then
            call VESUPGOldroyldBTau
     &      (
     &    RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &    GradTijk, Adim(33), lambda, nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
          endif
                  
        case default      
          err = FAILURE()
          call WriteErrMessage(err,'Model Viscoelastic')
          return 
      end select      

      if(stabLC)then 

        call VEOldroyldBTau
     &    (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &  GradTijk, stabLCParam, lambda, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, DG, err
     &    )
      
        if(SUPG)then
          call VESUPGOldroyldBTau
     &      (
     &    RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &    GradTijk, stabLCParam, lambda, nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
        endif
      endif
      
      err = OK()
      return 
      end subroutine Viscoelastic 
!======================================================================!
! EQUATION DE LA VISCOELASTICITE POUR LA CONFORMATION EN LOG           !
!======================================================================!  
      subroutine ViscoelasticConfLog
     &   (
     &   RW, ED, Sij, dSijdt, FaceDDL, PhiTij, PhiTij2D, inflowFace, 
     &   BkGradPhiTij, nbPhiTij, Sijk, dSijkdt, GradSijk, PhiU, 
     &   BkGradPhiU, nbPhiU, Uk, GradUk, FaceUk, UNI, unsteady, Cj,  
     &   time, Forcek, SUPG, DG, Adim, lambda,  
     &   lambda2D, eta, eps, alpha, nbQuad, Weight, jac, elDim, 
     &   elNbFace, FaceNormal, nbQuad2D, Weight2D, FaceJac2D, buildmat, 
     &   diff, elMat, elRHS, err
     &   )
      implicit none
! ARGUMENTS
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: Sij
      double precision, dimension(:,:,:), intent(in)  :: dSijdt
      double precision, dimension(:,:,:,:), intent(in):: FaceDDL
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: PhiTij2D
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:), intent(in)  :: Sijk 
      double precision, dimension(:,:,:), intent(in)  :: dSijkdt
      double precision, dimension(:,:,:,:), intent(in):: GradSijk
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      double precision, dimension(:,:,:), intent(in)  :: Forcek
      logical, intent(in)                             :: SUPG
      logical, intent(in)                             :: DG 
      double precision, dimension(:), intent(in)      :: Adim
      double precision, dimension(:), intent(in)      :: lambda 
      double precision, dimension(:,:), intent(in)    :: lambda2D
      double precision, dimension(:), intent(in)      :: eta 
      double precision, dimension(:), intent(in)      :: eps 
      double precision, dimension(:), intent(in)      :: alpha 
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err   

! VARIABLES 
      integer                                         :: j,i
      integer                                         :: n 
      character(len=16)                               :: buffer  
      double precision, dimension(6,6)                :: M 
      double precision, dimension(18,18)              :: M1 
      double precision, dimension(6)                  :: V
      integer                                         :: info
      double precision                                :: ddum 
      double precision                                :: ddum1
      double precision, dimension(6)                  :: a
      double precision                                :: sigma 
      logical                                         :: ldum 

! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady)then 
        call VETimeMassTauLC
     &  (
     &  RW, ED, dSijdt, PhiTij, nbPhiTij, Cj, Adim(30), nbQuad, 
     &  weight, jac,buildMat, diff, elMat, elRHS, DG, err
     &  )
         
        if(SUPG)then
          call VESUPGTimeMassTauLC
     &    (
     &    RW, ED, PhiU, nbPhiU, dSijdt, PhiTij, BkGradPhiTij, nbPhiTij, 
     &    Uk, dSijkdt, Cj, Adim(30), nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
        endif         
      endif

! LE TERME DE CONVECTION
      call VEConvecTauLC
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Sij, PhiTij, BkGradPhiTij, nbPhiTij, 
     &  GradSijk, Adim(31), nbQuad, weight, jac, buildMat, diff, 
     &  elMat, elRHS, DG, err
     &  )
     
      if(SUPG)then
        call VESUPGConvecTauLC
     &  (
     &  RW, ED, PhiU, nbPhiU, UNI, Sij, BkGradPhiTij, nbPhiTij, Uk,  
     &  GradSijk, Adim(31), nbQuad, weight, jac, elDim,  
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )
      endif

! LE FLUX NUMERIQUE
      if(DG)then
        call VENumFluxTijLC
     &  (
     &  RW, ED, Sij, FaceDDL, PhiTij2D, nbPhiTij, FaceUk, inflowFace,   
     &  Adim(31), lambda2D, elNbFace, FaceNormal, nbQuad2D, weight2D,  
     &  FaceJac2D, elMat, elRHS, err
     &  )
      endif

! LE TERME RHS DE LA CONFORMATION EN LOG 
      call VEForce
     &  (
     &  RW, ED, PhiTij, nbPhiTij, Forcek, 1.0d0, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &  )

      if(SUPG)then 
        call VESUPGForce
     &    (
     &    RW, ED, PhiTij, BkGradPhiTij, nbPhiTij, PhiU, nbPhiU, Uk, 
     &    Forcek, 1.0d0, nbQuad, weight, jac, elDim, 
     &    buildMat, diff, elMat, elRHS, DG, err
     &    )
      endif  


      err = OK()
      return 
      end subroutine ViscoelasticConfLog
!======================================================================!
! EQUATION DE LA CHALEUR                                               !
!======================================================================!      
      subroutine Heat
     &   (
     &   RW, ED, T, dTdt, PhiT, BkGradPhiT, nbPhiT, GradTk, PhiU, 
     &   BkGradPhiU, nbPhiU,  Uk, GammaUk, BkCurlPsiH, nbPsiH, CurlHk,  
     &   FDrhok, FDmuk, dFDmuk, HTCvk, HTCkk, HTaTk, dHTaTk, 
     &   convectionT, unsteady, Cj, time, ViscDiss, Joule, EMrhok, 
     &   dEMrhok, ExtForce, Forcek, DForcek, Adim, nbQuad, Weight, jac, 
     &   buildmat, diff, elMat, elRHS, err
     &   )
      implicit none 
! ARGUMENTS
      type(HTResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:,:), intent(in)  :: BkCurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, dimension(:), intent(in)      :: HTCvk
      double precision, dimension(:), intent(in)      :: HTCkk
      double precision, dimension(:), intent(in)      :: HTaTk
      double precision, dimension(:,:), intent(in)    :: dHTaTk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      logical, intent(in)                             :: convectionT 
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: ViscDiss
      logical, intent(in)                             :: Joule
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err   
      
! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady) then
         call HTMassT
     &   (
     &   RW, ED, dTdt, PhiT, nbPhiT, FDrhok, HTCvk, Cj, Adim(13),  
     &   nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &   )
      endif
      
! LE TERME DE CONVECTION 
      if(convectionT)then 
         call HTConvectionT
     &   (
     &   RW, ED, PhiU, nbPhiU, Uk, T, PhiT, BkGradPhiT, nbPhiT, GradTk, 
     &   FDrhok, HTCvk, Adim(14), nbQuad, weight, jac, buildMat, diff,  
     &   elMat, elRHS, err
     &   )
      endif 
      
! LE TERME DE DIFFUSION
      call HTDiffusionT
     &  (
     &  RW, ED, nbPhiU, T, BkGradPhiT, nbPhiT, GradTk, FDrhok, HTCvk, 
     &  HTCkk, HTaTk, dHTaTk, Adim(15), Adim(16), nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
           
! LA DISSIPATION VISCUEUSE
      if(ViscDiss)then 
         call HTViscDiss
     &   (
     &   RW, ED, BkGradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, FDmuk, 
     &   dFDmuk, Adim(17), nbQuad, weight, jac, buildMat, diff, elMat, 
     &   elRHS, err
     &   )
      endif
      
! L'EFFET JOULE
      if(Joule)then 
         call HTJoule
     &   (
     &   RW, ED, PhiT, nbPhiT, BkCurlPsiH, nbPsiH, CurlHk, EMrhok, 
     &   dEMrhok, Adim(18), nbQuad, weight, jac, buildMat, diff, elMat, 
     &   elRHS, err
     &   )
      endif
      
! TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
         call HTForce
     &   (
     &   RW, ED, PhiT, nbPhiT, Forcek, DForcek, Adim(19), nbQuad, 
     &   weight, jac, buildMat, diff, elMat, elRHS, err
     &   )
      endif

      err = OK()
      return      
      end subroutine Heat
!======================================================================!
! EQUATION DE TRANSPORT                                                !
!======================================================================!      
      subroutine Transport
     &   (
     &   RW, ED, F, dFdt, FaceDDL, PhiF, PhiF2D, inflowFace, BkGradPhiF, 
     &   nbPhiF, Fk, dFkdt, GradFk, FID, PhiU, BkGradPhiU, nbPhiU,  Uk,
     &   FaceUk, UNI, unsteady, Cj, time, ExtForce, Forcek, DForcek, 
     &   Masse, SUPG, DG, Adim, nbQuad, Weight, jac, elDim, elNbFace, 
     &   FaceNormal, nbQuad2D, Weight2D, FaceJac2D, buildmat, diff,  
     &   elMat, elRHS, err
     &   )
      implicit none
! ARGUMENTS
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: FaceDDL
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: PhiF2D
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:), intent(in)      :: Fk 
      double precision, dimension(:), intent(in)      :: dFkdt
      double precision, dimension(:,:), intent(in)    :: GradFk
      integer, intent(in)                             :: FID
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      logical, intent(in)                             :: Masse 
      logical, intent(in)                             :: SUPG
      logical, intent(in)                             :: DG 
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err   

      integer   :: j, n
      
! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady)then 
         call TRTimeMassF
     &   (
     &   RW, ED, dFdt, PhiF, nbPhiF, FID, Cj, Adim(20), nbQuad, weight, 
     &   jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
         
         if(SUPG)then
            call TRSUPGTimeMassF
     &      (
     &      RW, ED, PhiU, nbPhiU, dFdt, PhiF, BKGradPhiF, nbPhiF, Uk, 
     &      dFkdt, FID, Cj, Adim(20), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif         
      endif
      
! LE TERME DE TRANSPORT 
      call TRTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, F, PhiF, BKGradPhiF, nbPhiF, GradFk, 
     &  FID, Adim(21), nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
     
      if(SUPG)then
         call TRSUPGTransportF
     &   (
     &   RW, ED, PhiU, nbPhiU, UNI, F, BKGradPhiF, nbPhiF, FID, Uk, 
     &   GradFk, Adim(21), nbQuad, weight, jac, elDim, buildMat, diff,  
     &   elMat, elRHS, DG, err
     &   )
      endif

! LE FLUX NUMERIQUE
      if(DG)then
        call TRNumFluxF
     &  (
     &  RW, ED, F, FaceDDL, PhiF2D, nbPhiF, FaceUk, inflowFace, 
     &  Adim(21), elNbFace, FaceNormal, nbQuad2D, weight2D, FaceJac2D,  
     &  elMat, elRHS, err
     &  ) 
      endif

! LE TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
         call TRForce
     &   (
     &   RW, ED, PhiF, nbPhiF, FID, Forcek, DForcek, Adim(22), nbQuad, 
     &   weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
     
         if(SUPG)then 
            call TRSUPGForce
     &      (
     &      RW, ED, PhiF, BkGradPhiF, nbPhiF, FID, PhiU, nbPhiU, Uk, 
     &      Forcek, DForcek, Adim(22), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif 
      endif 

! LE TERME DE MASSE
      if(Masse)then 
         call TRMassF
     &   (
     &   RW, ED, F, PhiF, nbPhiF, FID, Adim(28), nbQuad, weight, 
     &   jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
         
         if(SUPG)then
            call TRSUPGMassF
     &      (
     &      RW, ED, PhiU, nbPhiU, F, PhiF, BKGradPhiF, nbPhiF, Uk, 
     &      Fk, FID, Adim(28), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif         
      endif

      err = OK()
      return 
      end subroutine Transport 
!======================================================================!
! EQUATION DES COURANTS DE FOUCAULT                                    !
!======================================================================!
      subroutine  EddyCurrent
     &   (
     &   RW, ED, H, dHdt, BkPsiH, BkCurlPsiH, BkGradPsiH, nbPsiH, Hk,  
     &   dHkdt, CurlHk, GradHk, L, BkGradPhiL, nbPhiL, PhiU, 
     &   BkGradPhiU, nbPhiU, Uk, GradUk, EMmuk, EMrhok, dEMrhok, 
     &   regularized, eps, mixed, unsteady, Cj, time, Ohm, ExtForce, 
     &   Forcek, DForcek, Adim, nbQuad, Weight, jac, buildmat, diff, 
     &   elMat, elRHS, err
     &   )
      implicit none 
! ARGUMENTS
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:,:,:), intent(in)  :: BkPsiH
      double precision, dimension(:,:,:), intent(in)  :: BkCurlPsiH
      double precision, dimension(:,:,:,:), intent(in):: BkGradPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: dHkdt 
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:,:), intent(in)  :: GradHk
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: L
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiL
      integer, intent(in)                             :: nbPhiL
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:)                :: dEMrhok
      logical, intent(in)                             :: regularized
      double precision, intent(in)                    :: eps
      logical, intent(in)                             :: mixed
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: Ohm 
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 


! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady) then
         call EMMassH
     &   (
     &   RW, ED, H, dHdt, BkPsiH, nbPsiH, Hk, DHkDt, Cj, EMmuk, 
     &   Adim(23), nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &   err
     &   )   
      endif
      
! LE TERME DE "DIFFUSION"
      call EMCurlCurlH
     &  (
     &  RW, ED, H, BkCurlPsiH, nbPsiH, CurlHk, EMrhok, dEMrhok,  
     &  Adim(24), nbQuad, Weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
     
! STABILISATIONS
      if(mixed)then
         call EMMixedH
     &   (
     &   RW, ED, H, BkPsiH, nbPsiH, Hk, L, BkGradPhiL, nbPhiL, EMmuk, 
     &   Adim(27), nbQuad, Weight, jac, buildMat, diff, elMat, elRHS, 
     &   err
     &   )
      endif
      
      if(regularized)then
         call EMRegularizedH
     &   (
     &   RW, ED, H, BkPsiH, nbPsiH, eps, nbQuad, Weight, jac, buildMat, 
     &   diff, elMat, elRHS, err
     &   )
      endif
      
! FORCE D'OHM (MHD) 
! NOTE : SEULEMENT MU CONSTANTE EST GEREE 
      if(Ohm)then 
         call EMOhm
     &   (
     &   RW, ED, PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, BkPsiH, 
     &   BkGradPsiH, nbPsiH, Hk, GradHk, EMmuk, Adim(25), nbQuad, 
     &   weight, jac, buildMat, diff, elMat, elRHS, err
     &   )
      endif
      
! TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
         call EMForce
     &   (
     &   RW, ED, BkPsiH, nbPsiH, Forcek, DForcek, Adim(26), nbQuad, 
     &   weight, jac, buildMat, diff, elMat, elRHS, err
     &   )
      endif

      err = OK()
      return
      end subroutine EddyCurrent
!======================================================================!
! EQUATION DE DARCY                                            !
!======================================================================!  
      subroutine PorousMedia
     &  (
     &   RW, ED, U, PsiU, nbPsiU, Uk, BkGradPsiU, P, PhiP, nbPhiP, 
     &   ExtForce, Forcek, DForcek, PMDiffCoeffk, PMReactCoeffk, Adim,
     &   nbQuad, Weight, jac, buildmat, diff, elMat, elRHS, err
     &  )
      implicit none
! ARGUMENTS
      type(PMResiduWorkspace), intent(inout)         :: RW
      type(ElementData), intent(in)                  :: ED
      double precision, dimension(:), intent(in)     :: U
      double precision, dimension(:,:,:),intent(in)  :: PsiU
      integer, intent(in)                            :: nbPsiU
      double precision, dimension(:,:), intent(in)   :: Uk
      double precision,dimension(:,:,:,:),intent(in) :: BkGradPsiU
      double precision, dimension(:), intent(in)     :: P
      double precision, dimension(:,:), intent(in)   :: PhiP
      integer, intent(in)                            :: nbPhiP
      logical, intent(in)                            :: ExtForce
      double precision, dimension(:), intent(in)     :: Forcek
      double precision, dimension(:,:),intent(in)    :: DForcek
!       logical, intent(in)                          :: gravity 
!       double precision, dimension(:,:), intent(in) :: Gravityk
!       double precision, dimension(:), intent(in)   :: FDrhok
      double precision, dimension(:), intent(in)     :: PMDiffCoeffk
      double precision, dimension(:), intent(in)     :: PMReactCoeffk
      double precision, dimension(:), intent(in)     :: Adim
      integer, intent(in)                            :: nbQuad
      double precision, dimension(:), intent(in)     :: weight
      double precision, intent(in)                   :: jac
      logical, intent(in)                            :: buildMat
      logical, intent(in)                            :: diff
      double precision,dimension(:,:),intent(inout)  :: elMat
      double precision, dimension(:), intent(inout)  :: elRHS
      integer, intent(out)                           :: err 
      
! VARIABLES
      double precision, dimension(3)            :: Omega    
      integer                                   :: i, j 

! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE DARCY
! LE TERME DE MASSE DU CHAMP DE VITESSE 
      call PMMassU
     &  (
     &  RW, ED, U, PsiU, nbPsiU, PMDiffCoeffk, Adim(36), nbQuad, weight,
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )

! LE TERME DE MASSE DE LA PRESSION
      call PMMassP
     &  (
     &  RW, ED, P, PhiP, nbPhiP, PMReactCoeffk, Adim(39), nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )

! LE TERME DE PRESSION ET DE CONTINUITE
      call PMPressCont
     &  (
     &  RW, ED, U, PsiU, BkGradPsiU, nbPsiU, P, PhiP, nbPhiP, Adim(37), 
     &  Adim(38), nbQuad, Weight, jac, buildmat, diff, elMat, elRHS, err
     &  )

! LE TERME DE FORCE
! FORCE GRAVITATIONNELLE
!       if(gravity)then
!          call PMGravity
!      &   (
!      &   RW, ED, PhiU, nbPhiU, Gravityk, FDrhok, Adim(6), nbQuad, 
!      &   Weight, jac, buildmat, diff, elMat, elRHS, err
!      &   ) 
!       endif

! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT 
      if(ExtForce)then
         call PMForce
     &   (
     &   RW, ED, PhiP, nbPhiP, Forcek, DForcek, Adim(40), nbQuad, 
     &   Weight, jac, buildmat, diff, elMat, elRHS, err
     &   )
      endif
      
      err = OK()
      return
      end subroutine PorousMedia
!======================================================================!
! EQUATION DE TRANSPORT                                                !
!======================================================================!      
      subroutine PMTransport
     &   (
     &   RW, ED, F, dFdt, FaceDDL, PhiF, PhiF2D, inflowFace, BkGradPhiF, 
     &   nbPhiF, Fk, dFkdt, GradFk, FID, PsiU, BkGradPsiU, nbPsiU,  Uk,
     &   FaceUk, UVI, unsteady, Cj, time, ExtForce, Forcek, DForcek, 
     &   Masse, SUPG, DG, Adim, nbQuad, Weight, jac, elDim, elNbFace, 
     &   FaceNormal, nbQuad2D, Weight2D, FaceJac2D, buildmat, diff,  
     &   elMat, elRHS, err
     &   )
      implicit none
! ARGUMENTS
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: FaceDDL
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: PhiF2D
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:), intent(in)      :: Fk 
      double precision, dimension(:), intent(in)      :: dFkdt
      double precision, dimension(:,:), intent(in)    :: GradFk
      integer, intent(in)                             :: FID
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      double precision, dimension(:,:,:,:), intent(in):: BkGradPsiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      integer, intent(in)                             :: nbPsiU
      type(VectInterp), intent(in)                    :: UVI
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      logical, intent(in)                             :: Masse 
      logical, intent(in)                             :: SUPG
      logical, intent(in)                             :: DG 
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err   

      integer   :: j, n
      
! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady)then 
         call TRTimeMassF
     &   (
     &   RW, ED, dFdt, PhiF, nbPhiF, FID, Cj, Adim(20), nbQuad, weight, 
     &   jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
         
         if(SUPG)then
            call PMTRSUPGTimeMassF
     &      (
     &      RW, ED, PsiU, nbPsiU, dFdt, PhiF, BKGradPhiF, nbPhiF, Uk, 
     &      dFkdt, FID, Cj, Adim(20), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif         
      endif
      
! LE TERME DE TRANSPORT 
      call PMTRTransportF
     &  (
     &  RW, ED, PsiU, nbPsiU, Uk, F, PhiF, BKGradPhiF, nbPhiF, GradFk, 
     &  FID, Adim(21), nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
     
      if(SUPG)then
         call PMTRSUPGTransportF
     &   (
     &   RW, ED, PsiU, nbPsiU, UVI, F, BKGradPhiF, nbPhiF, FID, Uk, 
     &   GradFk, Adim(21), nbQuad, weight, jac, elDim, buildMat, diff,  
     &   elMat, elRHS, DG, err
     &   )
      endif

! LE FLUX NUMERIQUE
      if(DG)then
        call TRNumFluxF
     &  (
     &  RW, ED, F, FaceDDL, PhiF2D, nbPhiF, FaceUk, inflowFace, 
     &  Adim(21), elNbFace, FaceNormal, nbQuad2D, weight2D, FaceJac2D,  
     &  elMat, elRHS, err
     &  ) 
      endif

! LE TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
         call TRForce
     &   (
     &   RW, ED, PhiF, nbPhiF, FID, Forcek, DForcek, Adim(22), nbQuad, 
     &   weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
     
         if(SUPG)then 
            call PMTRSUPGForce
     &      (
     &      RW, ED, PhiF, BkGradPhiF, nbPhiF, FID, PsiU, nbPsiU, Uk, 
     &      Forcek, DForcek, Adim(22), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif 
      endif 

! LE TERME DE MASSE
      if(Masse)then 
         call TRMassF
     &   (
     &   RW, ED, F, PhiF, nbPhiF, FID, Adim(28), nbQuad, weight, 
     &   jac, buildMat, diff, elMat, elRHS, DG, err
     &   )
         
         if(SUPG)then
            call PMTRSUPGMassF
     &      (
     &      RW, ED, PsiU, nbPsiU, F, PhiF, BKGradPhiF, nbPhiF, Uk, 
     &      Fk, FID, Adim(28), nbQuad, weight, jac, elDim, 
     &      buildMat, diff, elMat, elRHS, DG, err
     &      )
         endif         
      endif
      
      err = OK()
      return 
      end subroutine PMTransport          
!======================================================================!
! EQUATION DE MAXWELL FORME MIXTE                                      !
!======================================================================!
      subroutine MaxwellDGNodal
     &   (
     &   RW, ED, H, dHdt, PhiH, BkGradPhiH, nbPhiH, Hk, dHkdt, FaceDDLH,  
     &   PhiH2D, E, dEdt, PhiE, BkGradPhiE, nbPhiE, Ek, FaceDDLE,PhiE2D, 
     &   PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, EMmuk, EMrhok, EMmuk2D, 
     &   EMrhok2D, EMrhokStar2D, unsteady, Cj, time, Ohm, ExtForce, 
     &   Forcek, Adim, nbQuad, Weight, jac, elNbFace, FaceNormal, 
     &   nbQuad2D, Weight2D, FaceJac2D, BndFace, buildmat, diff, elMat, 
     &   elRHS, isVarFaceInt, err
     &   )
      implicit none 
! ARGUMENTS
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:,:), intent(in)    :: PhiH
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiH
      integer, intent(in)                             :: nbPhiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: dHkdt 
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLH 
      double precision, dimension(:,:,:), intent(in)  :: PhiH2D
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:), intent(in)      :: dEdt
      double precision, dimension(:,:), intent(in)    :: PhiE 
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiE
      integer, intent(in)                             :: nbPhiE
      double precision, dimension(:,:), intent(in)    :: Ek 
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLE 
      double precision, dimension(:,:,:), intent(in)  :: PhiE2D
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: EMmuk2D
      double precision, dimension(:,:), intent(in)    :: EMrhok2D
      double precision, dimension(:,:), intent(in)    :: EMrhokStar2D
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: Ohm 
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, dimension(:), intent(in)               :: BndFace
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, dimension(:,:), intent(in)             :: isVarFaceInt
      integer, intent(out)                            :: err 

      integer   :: i, j

! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! LE TERME TRANSITOIRE
      if(unsteady) then
        call EMDGTimeMassH
     &  (
     &  RW, ED, dHdt, PhiH, nbPhiH, Cj, Adim(23), EMmuk, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      endif
!         call EMDGMassH
!      &  (
!      &  RW, ED, H, PhiH, nbPhiH, Adim(42), nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
      
! LE TERME DE CurlE 
      call EMDGCurlE
     &     (
     &  RW, ED, H, PhiH, nbPhiH, E, BkGradPhiE, nbPhiE, EMrhok,   
     &  Adim(42), nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &  err
     &     )



! LE TERME DE MASSE E 
!       call EMDGTimeMassE
!      &  (
!      &  RW, ED, dEdt, PhiE, nbPhiE, nbPhiB, Cj, Adim(44), nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )

      call EMDGMassE
     &  (
     &  RW, ED, E, PhiE, nbPhiE, nbPhiH, Adim(43), nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )

! LE TERME DE CurlH
      call EMDGCurlH
     &  (
     &  RW, ED, H, BkGradPhiH, nbPhiH, E, PhiE, nbPhiE, EMrhok, EMmuk,  
     &  Adim(44) ,nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &  err
     &  )
 
! FLUX NUMERIQUE ASSOCIE AU CHAMP MAGNETIQUE (1er EQ)
      call EMNumFluxH
     &  (
     &  RW, ED, H, FaceDDLH, PhiH2D, nbPhiH, E, FaceDDLE, PhiE2D,  
     &  nbPhiE, Adim(42), EMrhok2D, EMrhokStar2D, elNbFace, FaceNormal,   
     &  nbQuad2D, weight2D, FaceJac2D, BndFace, elMat, elRHS, 
     &  isVarFaceInt, err
     &  )
! FLUX NUMERIQUE ASSOCIE AU CHAMP ELECTRIQUE (2e EQ)
      call EMNumFluxE
     &  (
     &  RW, ED, H, FaceDDLH, PhiH2D, nbPhiH, E, FaceDDLE, PhiE2D,  
     &  nbPhiE, Adim(44), EMrhok2D, EMrhokStar2D, EMmuk2D, elNbFace,  
     &  FaceNormal, nbQuad2D, weight2D, FaceJac2D, BndFace, elMat, 
     &  elRHS, isVarFaceInt, err
     &  )
      
! FORCE D'OHM (MHD) 
! NOTE : SEULEMENT MU CONSTANTE EST GEREE 
      if(Ohm)then 
         call EMDGOhm
     &  (
     &  RW, ED, Uk, H, PhiH, nbPhiH, PhiE, nbPhiE, EMmuk, Adim(25), 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      endif
      
! TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
        call EMDGForce
     &  (
     &  RW, ED, PhiH, nbPhiH, Forcek, Adim(26), nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      endif


      err = OK()
      return
      end subroutine MaxwellDGNodal
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MaxwellDGNedelec
     &   (
     &   RW, ED, H, dHdt, BkPsiH, BkCurlPsiH, nbPsiH, Hk,dHkdt,FaceDDLH,  
     &   PsiH2D, E, dEdt, BkPsiE, BkCurlPsiE, nbPsiE,Ek,FaceDDLE,PsiE2D, 
     &   PhiU, BkGradPhiU, nbPhiU, Uk, GradUk, EMmuk, EMrhok, EMmuk2D, 
     &   EMrhok2D, unsteady, Cj, time, Ohm, ExtForce, Forcek, Adim,
     &   nbQuad, Weight, jac, elNbFace, FaceNormal, nbQuad2D, Weight2D,
     &   FaceJac2D, BndFace, buildmat, diff, elMat, elRHS, err
     &   )
      implicit none 
! ARGUMENTS
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:,:,:), intent(in)  :: BkPsiH
      double precision, dimension(:,:,:), intent(in)  :: BkCurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: dHkdt 
      double precision, dimension(:,:), intent(in)    :: FaceDDLH 
      double precision, dimension(:,:,:,:), intent(in):: PsiH2D
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:), intent(in)      :: dEdt
      double precision, dimension(:,:,:), intent(in)  :: BkPsiE 
      double precision, dimension(:,:,:), intent(in)  :: BkCurlPsiE
      integer, intent(in)                             :: nbPsiE
      double precision, dimension(:,:), intent(in)    :: Ek 
      double precision, dimension(:,:), intent(in)    :: FaceDDLE 
      double precision, dimension(:,:,:,:), intent(in):: PsiE2D
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: BkGradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: EMmuk2D
      double precision, dimension(:,:), intent(in)    :: EMrhok2D
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: Ohm 
      logical, intent(in)                             :: ExtForce
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:), intent(in)      :: Adim
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, dimension(:), intent(in)               :: BndFace
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

      integer   :: i, j

! ! CONSTRUCTION DU SYSTEME ELEMENTAIRE ELEMENTAIRE 
! ! LE TERME TRANSITOIRE
      if(unsteady) then
         call EMDGVTimeMassH
     &   (
     &   RW, ED, H, dHdt, BkPsiH, nbPsiH, Hk, DHkDt, Cj, EMmuk, 
     &   Adim(23), nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &   err
     &   )   
      endif

! LE TERME DE CurlE 

      call EMDGVCurlE
     &  (
     &  RW, ED, H, BkPsiH, nbPsiH, E, BkCurlPsiE, nbPsiE, EMrhok, 
     &  Adim(42), nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &  err
     &  )


! LE TERME DE MASSE E 
      call EMDGVMassE
     &  (
     &  RW, ED, E, BkPsiE, nbPsiE, nbPsiH, Adim(43), nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )

! LE TERME DE CurlH
      call EMDGVCurlH
     &  (
     &  RW, ED, H, BkCurlPsiH, nbPsiH, E, BkPsiE, nbPsiE, EMrhok, 
     &  Adim(44), nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &  err
     &  )       

 
! FLUX NUMERIQUE ASSOCIE AU CHAMP MAGNETIQUE (1er EQ)
      call EMVNumFluxH
     &  (
     &  RW, ED, H, FaceDDLH, PsiH2D, nbPsiH, E, FaceDDLE, PsiE2D,  
     &  nbPsiE, Adim(42), elNbFace, FaceNormal, nbQuad2D, weight2D,  
     &  FaceJac2D, BndFace, elMat, elRHS, err
     &  )


! FLUX NUMERIQUE ASSOCIE AU CHAMP ELECTRIQUE (2e EQ)
      call EMVNumFluxE
     &  (
     &  RW, ED, H, FaceDDLH, PsiH2D, nbPsiH, E, FaceDDLE, PsiE2D,  
     &  nbPsiE, Adim(44), elNbFace, FaceNormal, nbQuad2D, weight2D, 
     &  FaceJac2D, BndFace, elMat, elRHS, err
     &  )

      
! FORCE D'OHM (MHD) 
! NOTE : SEULEMENT MU CONSTANTE EST GEREE 
      if(Ohm)then 
         call EMDGVOhm
     &  (
     &  RW, ED, Uk, H, BkPsiH, nbPsiH, BkPsiE, nbPsiE, EMmuk, Adim(25), 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      endif
      
! TERME SOURCE OU DE FORCE EXTERNE
      if(ExtForce)then 
        call EMDGVForce
     &  (
     &  RW, ED, BkPsiH, nbPsiH, Forcek, Adim(26), nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      endif


      err = OK()
      return
      end subroutine MaxwellDGNedelec
!======================================================================!
!                                                                      !
!======================================================================!          
      end module LocalEquationsMod