      module ElectroMagResiduMod
      use ErrorMod
      use ElementMod
      use QuadratureMod
      use BlasAddonsMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: EMResiduWorkspace
      private
      double precision, dimension(:), pointer      :: RESIDU    =>NULL()
      double precision, dimension(:,:), pointer    :: VRESIDU   =>NULL()
      double precision, dimension(:,:), pointer    :: DVRESIDU  =>NULL()
      logical :: INITIALIZED = .false.
      end type EMResiduWorkspace
      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: EMDCurlCurlH
      private                                   :: EMDOhm
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(EMResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'EMResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'EMResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine EMResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(EMResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)

      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine EMResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMMassH
     &  (
     &  RW, ED, H, dHdt, PsiH, nbPsiH, Hk, DHkDt, Cj, EMmuk, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: DHkDt      
      double precision, intent(in)                    :: Cj
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: HOffset      = 0
      integer                                   :: LINDEX       = 0 
      integer                                   :: FINDEX       = 0
      integer                                   :: CINDEX       = 0 
      
! INITIALISATION
      HOffset = getElVarOffset(ED,'H',err)

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &       (PsiH(n,1,k)*PsiH(1:nbPsiH,1,k)   
     &      + PsiH(n,2,k)*PsiH(1:nbPsiH,2,k)   
     &      + PsiH(n,3,k)*PsiH(1:nbPsiH,3,k))*EMmuk(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH
         CINDEX = HOffset + n
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  + RW%RESIDU(1:nbPsiH)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        - RW%RESIDU(1:nbPsiH)*dHdt(n)
      enddo 
  
      err = OK()
      return
      end subroutine EMMassH    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMRegularizedH
     &  (
     &  RW, ED, H, PsiH, nbPsiH, eps, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, intent(in)                    :: eps
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: HOffset      = 0
      integer                                   :: LINDEX       = 0 
      integer                                   :: FINDEX       = 0
      integer                                   :: CINDEX       = 0 
      
! INITIALISATION
      HOffset = getElVarOffset(ED,'H',err)

! INITIALISATION
! CONSTRUCTION DU TERME DE STABILILISATION
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (PsiH(n,1,k)*PsiH(1:nbPsiH,1,k)
     &      +PsiH(n,2,k)*PsiH(1:nbPsiH,2,k)
     &      +PsiH(n,3,k)*PsiH(1:nbPsiH,3,k))
     &      *weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*eps

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH
         CINDEX = HOffset + n
         
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &                                  + RW%RESIDU(1:nbPsiH)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
!          elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
!      &                          - RW%RESIDU(1:nbPsiH)*H(n)
      enddo 
      
      err = OK()
      return
      end subroutine EMRegularizedH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMMixedH
     &  (
     &  RW, ED, H, PsiH, nbPsiH, Hk, L, GradPhiL, nbPhiL, EMmuk, A, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: L
      double precision, dimension(:,:,:), intent(in)  :: GradPhiL
      integer, intent(in)                             :: nbPhiL
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: m            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: LOffset      = 0
      integer                                   :: HOffset      = 0 
      double precision                          :: norm
      


! INITIALISATION
      LOffset = getElVarOffset(ED,'L',err)    
      HOffset = getElVarOffset(ED,'H',err)
      
! ASSERTION : MU EST UN OPERATEUR DE KER(DIV) DANS  KER(DIV)

! INITIALISATION
! CONSTRUCTION DU TERME DE STABILILISATION
      do n = 1, nbPhiL
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))
         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (GradPhiL(n,1,k)*PsiH(1:nbPsiH,1,k)
     &     + GradPhiL(n,2,k)*PsiH(1:nbPsiH,2,k)
     &     + GradPhiL(n,3,k)*PsiH(1:nbPsiH,3,k))*weight(k)*EMmuk(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A

         
         CINDEX = LOffset + n
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  + RW%RESIDU(1:nbPsiH)
! SYMETRIE
            elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  + RW%RESIDU(1:nbPsiH)
         endif 

         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        - RW%RESIDU(1:nbPsiH)*L(n)
! SYMETRIE
         do m = 1, nbPsiH
            elRHS(CINDEX) = elRHS(CINDEX) - RW%RESIDU(m)*H(m)
         enddo
      enddo 
            
      err = OK()
      return
      end subroutine EMMixedH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMCurlCurlH
     &  (
     &  RW, ED, H, CurlPsiH, nbPsiH, CurlHk, EMrhok, dEMrhok, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk 
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: HOffset      = 0
      integer                                   :: LINDEX       = 0 
      integer                                   :: FINDEX       = 0
      integer                                   :: CINDEX       = 0 
      
! INITIALISATION
      HOffset = getElVarOffset(ED,'H',err)

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (CurlPsiH(n,1,k)*CurlPsiH(1:nbPsiH,1,k)
     &     + CurlPsiH(n,2,k)*CurlPsiH(1:nbPsiH,2,k) 
     &     + CurlPsiH(n,3,k)*CurlPsiH(1:nbPsiH,3,k))
     &      *EMrhok(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         CINDEX = HOffset + n
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH
         
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &                                  + RW%RESIDU(1:nbPsiH)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        - RW%RESIDU(1:nbPsiH)*H(n)
      enddo 
      
! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
      call EMDCurlCurlH
     &  (
     &  RW, ED, CurlPsiH, nbPsiH, CurlHk, dEMrhok, A, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )

      err = OK()
      return
      end subroutine EMCurlCurlH
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMDCurlCurlH
     &  (
     &  RW, ED, CurlPsiH, nbPsiH, CurlHk, dEMrhok, A, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk  
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: dEMrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

      double precision                          :: norm
      integer                                   :: HOffset      = 0
      integer                                   :: LINDEX       = 0 
      integer                                   :: FINDEX       = 0
      integer                                   :: CINDEX       = 0 
      
! INITIALISATION
      HOffset = getElVarOffset(ED,'H',err)

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DEMmuk
      norm = MAXVAL(ABS(dEMrhok(1:nbPsiH,1:nbQuad)))
      
      if(norm == 0.0d0)then 
         err = OK()
         return
      endif 

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME CURL
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (CurlHk(1,k)*CurlPsiH(1:nbPsiH,1,k)
     &     + CurlHk(2,k)*CurlPsiH(1:nbPsiH,2,k)
     &     + CurlHk(3,k)*CurlPsiH(1:nbPsiH,3,k))
     &      *dEMrhok(n,k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         CINDEX = HOffset + n
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH
         
         elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &                               + RW%RESIDU(1:nbPsiH)
      enddo

      err = OK()
      return
      end subroutine EMDCurlCurlH  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMForce
     &  (
     &  RW, ED, PsiH, nbPsiH, Forcek, DForcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      HOffset = getElVarOffset(ED,'H',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION DU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPsiH) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)
     &                       + (Forcek(1,k)*PsiH(1:nbPsiH,1,k)
     &                       +  Forcek(2,k)*PsiH(1:nbPsiH,2,k)
     &                       +  Forcek(3,k)*PsiH(1:nbPsiH,3,k)
     &                         )*weight(k)
      enddo      
      RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A
      
      FINDEX = HOffset + 1
      LINDEX = HOffset + nbPsiH
      
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPsiH)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(1,n,1:nbQuad))
            normInf = normInf + DNRMINF(nbQuad,DForcek(2,n,1:nbQuad))
            normInf = normInf + DNRMINF(nbQuad,DForcek(3,n,1:nbQuad))

            if(normInf > 0.0d0)then
               RW%RESIDU(1:nbPsiH) = 0.0d0
               
               do k = 1, nbQuad
                  RW%RESIDU(1:nbPsiH) =  RW%RESIDU(1:nbPsiH) 
     &            + (
     &            + DForcek(1,n,k)*PsiH(1:nbPsiH,1,k)
     &            + DForcek(2,n,k)*PsiH(1:nbPsiH,2,k)
     &            + DForcek(3,n,k)*PsiH(1:nbPsiH,3,k)
     &              )*weight(k)
               enddo 
               RW%RESIDU(1:nbPsiH)  = RW%RESIDU(1:3*nbPsiH)*ABS(jac)*A
               
               FINDEX = HOffset + 1
               LINDEX = HOffset + nbPsiH
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPsiH)
            endif
         enddo 
      endif 
      err = OK()
      return
      end subroutine EMForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMOhm
     &  (
     &  RW, ED, PhiU, GradPhiU, nbPhiU, Uk, GradUk, PsiH, GradPsiH, 
     &  nbPsiH, Hk, GradHk, EMmuk, A, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:,:,:), intent(in):: GradPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:), intent(in)  :: GradHk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: UOffset      = 0   
           
! INITIALISATION
      HOffset = getElVarOffset(ED,'H',err)
      
! CALCUL DU TERME DE FORCE DE OHM
      RW%RESIDU(1:nbPsiH) = 0.0d0  
      
      do k = 1, nbQuad
         do i = 1, 3
            do j = 1, 3
               RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)
     &         + (Hk(i,k)*GradUk(j,i,k) - Uk(i,k)*GradHk(j,i,k))
     &         *  EMmuk(k)*weight(k)*PsiH(1:nbPsiH,j,k)
            enddo 
         enddo
      enddo
      RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A
      
      FINDEX = HOffset + 1
      LINDEX = HOffset + nbPsiH
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPsiH)    
         
!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
         call EMDOhm
     &   (
     &   RW, ED, PhiU, GradPhiU, nbPhiU, Uk, GradUk, PsiH, GradPsiH, 
     &   nbPsiH, Hk, GradHk, EMmuk, A, nbQuad, weight, jac, buildMat, 
     &   diff, elMat, err
     &   )   
      endif
      
      err = OK()
      return 
      end subroutine EMOhm  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMDOhm
     &  (
     &  RW, ED, PhiU, GradPhiU, nbPhiU, Uk, GradUk, PsiH, GradPsiH, 
     &  nbPsiH, Hk, GradHk, EMmuk, A, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:,:,:), intent(in):: GradPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:), intent(in)  :: GradHk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: n
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: UOffset      = 0  
      integer                                   :: RFINDEX       = 0
      integer                                   :: RLINDEX       = 0
           
! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)
      HOffset = getElVarOffset(ED,'H',err)
      
! DERIVEE DE GATEAUX PAR RAPPORT A U     
      do n = 1, nbPhiU
         RW%RESIDU(1:3*nbPsiH) = 0.0d0
         do i = 1, 3
            do k = 1, nbQuad               
               FINDEX = (i-1)*nbPsiH + 1
               LINDEX = (i-1)*nbPsiH + nbPsiH
               
               RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX)
     &         + ((Hk(1,k)*GradPhiU(n,1,k)
     &           + Hk(2,k)*GradPhiU(n,2,k)
     &           + Hk(3,k)*GradPhiU(n,3,k))*PsiH(1:nbPsiH,i,k)
     &         -  (GradHk(i,1,k)*PsiH(1:nbPsiH,1,k)
     &           + GradHk(i,2,k)*PsiH(1:nbPsiH,2,k)
     &           + GradHk(i,3,k)*PsiH(1:nbPsiH,3,k))*PhiU(n,k))
     &         *EMmuk(k)*weight(k)
            enddo
         enddo
         RW%RESIDU(1:3*nbPsiH) = RW%RESIDU(1:3*nbPsiH)*ABS(jac)*A
      
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH 
         
         do i = 1, 3
            CINDEX  = UOffset + (i-1)*nbPhiU + n 
            RFINDEX = (i-1)*nbPsiH + 1
            RLINDEX = (i-1)*nbPsiH + nbPsiH
 
            
            elMat(FINDEX:LINDEX, CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &      + RW%RESIDU(RFINDEX:RLINDEX)
         enddo         
      enddo
      
! DERIVEE DE GATEAUX PAR RAPPORT A H         
      do n = 1, nbPsiH
         RW%RESIDU(1:nbPsiH) = 0.0d0
         do k = 1, nbQuad
            do i = 1, 3
               do j = 1, 3
                  RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)
     &            + (PsiH(n,i,k)*GradUk(j,i,k) 
     &             - Uk(i,k)*GradPsiH(n,j,i,k))
     &            *  EMmuk(k)*weight(k)*PsiH(1:nbPsiH,j,k)
               enddo 
            enddo
         enddo
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*A
      
         FINDEX = HOffset + 1
         LINDEX = HOffset + nbPsiH 
         CINDEX = HOffset + n
         
         elMat(FINDEX:LINDEX, CINDEX) = elMat(FINDEX:LINDEX,CINDEX) 
     &                                + RW%RESIDU(1:nbPsiH)
      enddo
      
      err = OK()
      return 
      end subroutine EMDOhm      
!======================================================================!
!                       GALERKIN DISCONTINUE                           !
!======================================================================!
      subroutine EMMassB
     &  (
     &  RW, ED, B, PhiB, nbPhiB, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: B
      double precision, dimension(:,:), intent(in)    :: PhiB
      integer, intent(in)                             :: nbPhiB
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0 
      integer                                   :: BOffset      = 0

! INITIALISATION
      BOffset = 0

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiB
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) +
     &      PhiB(n,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A
         
! COMPOSANTE B_1
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 1
         LINDEX = BOffset + nbPhiB
         CINDEX = BOffset + n
         VINDEX = n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*B(VINDEX)

! COMPOSANTE B_2
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + nbPhiB + 1
         LINDEX = BOffset + 2*nbPhiB
         CINDEX = BOffset + nbPhiB + n
         VINDEX = nbPhiB + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*B(VINDEX)

! COMPOSANTE B_3
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 2*nbPhiB + 1
         LINDEX = BOffset + 3*nbPhiB
         CINDEX = BOffset + 2*nbPhiB + n
         VINDEX = 2*nbPhiB + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*B(VINDEX)

      enddo

      err = OK()
      return
      end subroutine EMMassB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMTimeMassB
     &  (
     &  RW, ED, dBdt, PhiB, nbPhiB, Cj, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dBdt
      double precision, dimension(:,:), intent(in)    :: PhiB
      integer, intent(in)                             :: nbPhiB
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0 
      integer                                   :: BOffset      = 0

! INITIALISATION
      BOffset = 0

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiB
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) +
     &      PhiB(n,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A
         
! COMPOSANTE B_1
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 1
         LINDEX = BOffset + nbPhiB
         CINDEX = BOffset + n
         VINDEX = n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*dBdt(VINDEX)

! COMPOSANTE B_2
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + nbPhiB + 1
         LINDEX = BOffset + 2*nbPhiB
         CINDEX = BOffset + nbPhiB + n
         VINDEX = nbPhiB + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*dBdt(VINDEX)

! COMPOSANTE B_3
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 2*nbPhiB + 1
         LINDEX = BOffset + 3*nbPhiB
         CINDEX = BOffset + 2*nbPhiB + n
         VINDEX = 2*nbPhiB + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*dBdt(VINDEX)

      enddo

      err = OK()
      return
      end subroutine EMTimeMassB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMCurlE
     &  (
     &  RW, ED, B, PhiB, nbPhiB, E, GradPhiE, nbPhiE, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: B
      double precision, dimension(:,:), intent(in)    :: PhiB
      integer, intent(in)                             :: nbPhiB
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:,:,:), intent(in)  :: GradPhiE
      integer, intent(in)                             :: nbPhiE
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0 
      integer                                   :: BOffset      = 0
      integer                                   :: EOffset      = 0 

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11   0    0    0  A_15 A_16 |   | B_1 |   | F_1 |
! |   0  A_22   0  A_24   0  A_26 |   | B_2 |   | F_2 |
! |   0    0  A_33 A_34 A_35   0  | * | B_3 | = | F_3 |
! |   0  A_42 A_43 A_44   0    0  |   | E_1 |   |  0  |
! | A_51   0  A_53   0  A_55   0  |   | E_2 |   |  0  |
! | A_61 A_62   0    0    0  A_66 |   | E_3 |   |  0  |

! INITIALISATION
      BOffset = 0
      EOffset = 3*nbPhiB 


      do n = 1, nbPhiE

! CONSTRUCTION DU TERME A_15
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) -
     &      GradPhiE(n,3,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 1
         LINDEX = BOffset + nbPhiB
         CINDEX = EOffset + nbPhiE + n
         VINDEX = nbPhiE + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)

! CONSTRUCTION DU TERME A_16
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) +
     &      GradPhiE(n,2,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 1
         LINDEX = BOffset + nbPhiB
         CINDEX = EOffset + 2*nbPhiE + n
         VINDEX = 2*nbPhiE + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)

! CONSTRUCTION DU TERME A_24
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) +
     &      GradPhiE(n,3,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + nbPhiB + 1
         LINDEX = BOffset + 2*nbPhiB
         CINDEX = EOffset + n
         VINDEX = n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)

! CONSTRUCTION DU TERME A_26
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) -
     &      GradPhiE(n,1,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + nbPhiB + 1
         LINDEX = BOffset + 2*nbPhiB
         CINDEX = EOffset + 2*nbPhiE + n
         VINDEX = 2*nbPhiE + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)

! CONSTRUCTION DU TERME A_34
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) -
     &      GradPhiE(n,2,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 2*nbPhiB + 1
         LINDEX = BOffset + 3*nbPhiB
         CINDEX = EOffset + n
         VINDEX = n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)

! CONSTRUCTION DU TERME A_35
         call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiB) =
     &      RW%RESIDU(1:nbPhiB) +
     &      GradPhiE(n,1,k)*weight(k)*
     &      PhiB(1:nbPhiB,k)
         enddo 
         RW%RESIDU(1:nbPhiB)=RW%RESIDU(1:nbPhiB)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = BOffset + 2*nbPhiB + 1
         LINDEX = BOffset + 3*nbPhiB
         CINDEX = EOffset + nbPhiE + n
         VINDEX = nbPhiE + n 

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiB)*E(VINDEX)
         
      enddo

      err = OK()
      return
      end subroutine EMCurlE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMMassE
     &  (
     &  RW, ED, E, PhiE, nbPhiE, nbPhiB, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:,:), intent(in)    :: PhiE
      integer, intent(in)                             :: nbPhiE
      integer, intent(in)                             :: nbPhiB
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0
      integer                                   :: EOffset      = 0

! INITIALISATION
      EOffset = 3*nbPhiB

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiE
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) +
     &      PhiE(n,k)*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A
         
! COMPOSANTE E_1
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 1
         LINDEX = EOffset + nbPhiE
         CINDEX = EOffset + n
         VINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*E(VINDEX)

! COMPOSANTE E_2
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + nbPhiE + 1
         LINDEX = EOffset + 2*nbPhiE
         CINDEX = EOffset + nbPhiE + n
         VINDEX = nbPhiE + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*E(VINDEX)

! COMPOSANTE E_3
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 2*nbPhiE + 1
         LINDEX = EOffset + 3*nbPhiE
         CINDEX = EOffset + 2*nbPhiE + n
         VINDEX = 2*nbPhiE + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*E(VINDEX)

      enddo

      err = OK()
      return
      end subroutine EMMassE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMTimeMassE
     &  (
     &  RW, ED, dEdt, PhiE, nbPhiE, nbPhiB, Cj, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dEdt
      double precision, dimension(:,:), intent(in)    :: PhiE
      integer, intent(in)                             :: nbPhiE
      integer, intent(in)                             :: nbPhiB
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0 
      integer                                   :: EOffset      = 0

! INITIALISATION
      EOffset = 3*nbPhiB

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiE
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) +
     &      PhiE(n,k)*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A
         
! COMPOSANTE E_1
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 1
         LINDEX = EOffset + nbPhiE
         CINDEX = EOffset + n
         VINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*dEdt(VINDEX)

! COMPOSANTE E_2
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + nbPhiE + 1
         LINDEX = EOffset + 2*nbPhiE
         CINDEX = EOffset + nbPhiE + n
         VINDEX = nbPhiE + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*dEdt(VINDEX)

! COMPOSANTE E_3
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 2*nbPhiE + 1
         LINDEX = EOffset + 3*nbPhiE
         CINDEX = EOffset + 2*nbPhiE + n
         VINDEX = 2*nbPhiE + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*dEdt(VINDEX)

      enddo

      err = OK()
      return
      end subroutine EMTimeMassE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMCurlB
     &  (
     &  RW, ED, B, GradPhiB, nbPhiB, E, PhiE, nbPhiE, EMrhok, EMmuk, A, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: B
      double precision, dimension(:,:,:), intent(in)  :: GradPhiB
      integer, intent(in)                             :: nbPhiB
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:,:), intent(in)    :: PhiE
      integer, intent(in)                             :: nbPhiE
      double precision, dimension(:), intent(in)      :: EMrhok
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: VINDEX       = 0
      integer                                   :: BOffset      = 0
      integer                                   :: EOffset      = 0 

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11   0    0    0  A_15 A_16 |   | B_1 |   | F_1 |
! |   0  A_22   0  A_24   0  A_26 |   | B_2 |   | F_2 |
! |   0    0  A_33 A_34 A_35   0  | * | B_3 | = | F_3 |
! |   0  A_42 A_43 A_44   0    0  |   | E_1 |   |  0  |
! | A_51   0  A_53   0  A_55   0  |   | E_2 |   |  0  |
! | A_61 A_62   0    0    0  A_66 |   | E_3 |   |  0  |

! INITIALISATION
      BOffset = 0
      EOffset = 3*nbPhiB 


      do n = 1, nbPhiB

! CONSTRUCTION DU TERME A_42
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) +
     &      GradPhiB(n,3,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 1
         LINDEX = EOffset + nbPhiE
         CINDEX = BOffset + nbPhiB + n
         VINDEX = nbPhiB + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)

! CONSTRUCTION DU TERME A_43
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) -
     &      GradPhiB(n,2,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 1
         LINDEX = EOffset + nbPhiE
         CINDEX = BOffset + 2*nbPhiB + n
         VINDEX = 2*nbPhiB + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)

! CONSTRUCTION DU TERME A_51
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) -
     &      GradPhiB(n,3,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + nbPhiE + 1
         LINDEX = EOffset + 2*nbPhiE
         CINDEX = BOffset + n
         VINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)

! CONSTRUCTION DU TERME A_53
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) +
     &      GradPhiB(n,1,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + nbPhiE + 1
         LINDEX = EOffset + 2*nbPhiE
         CINDEX = BOffset + 2*nbPhiB + n
         VINDEX = 2*nbPhiB + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)

! CONSTRUCTION DU TERME A_61
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) +
     &      GradPhiB(n,2,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 2*nbPhiE + 1
         LINDEX = EOffset + 3*nbPhiE
         CINDEX = BOffset + n
         VINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)

! CONSTRUCTION DU TERME A_62
         call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiE) =
     &      RW%RESIDU(1:nbPhiE) -
     &      GradPhiB(n,1,k)*(EMrhok(k)/EMmuk(k))*weight(k)*
     &      PhiE(1:nbPhiE,k)
         enddo 
         RW%RESIDU(1:nbPhiE)=RW%RESIDU(1:nbPhiE)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = EOffset + 2*nbPhiE + 1
         LINDEX = EOffset + 3*nbPhiE
         CINDEX = BOffset + nbPhiB + n
         VINDEX = nbPhiB + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiE)*B(VINDEX)
         
      enddo

      err = OK()
      return
      end subroutine EMCurlB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMNumFluxB
     &  (
     &  RW, ED, B, FaceDDLB, PhiB2D, nbPhiB, E, FaceDDLE, PhiE2D,  
     &  nbPhiE, A, elNbFace, FaceNormal, nbQuad2D, weight2D,   
     &  FaceJac2D, BndFace, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENTS
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: B
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLB
      double precision, dimension(:,:,:), intent(in)  :: PhiB2D
      integer, intent(in)                             :: nbPhiB
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLE
      double precision, dimension(:,:,:), intent(in)  :: PhiE2D
      integer, intent(in)                             :: nbPhiE
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, dimension(:), intent(in)               :: BndFace
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err  

! VARIABLES
      integer                                     :: i 
      integer                                     :: n 
      integer                                     :: k 
      integer                                     :: LINDEX
      integer                                     :: CINDEX 
      integer                                     :: FINDEX
      integer                                     :: VINDEX 
      integer                                     :: BOffset      = 0
      integer                                     :: EOffset      = 0  

! INITIALISATION
      BOffset = 0
      EOffset = 3*nbPhiB 

      do i = 1, elNbFace

! COMPOSANTE DU FLUX POUR CHAMP ELECTRIQUE
        do n = 1, nbPhiE
    
          call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))
          do k = 1, nbQuad2D
!   INTEGRATION DE PhiE_j*PhiB_i
            RW%RESIDU(1:nbPhiB) = 
     &        RW%RESIDU(1:nbPhiB) +
     &        0.5d0*weight2D(k)*PhiE2D(i,n,k)*
     &        PhiB2D(i,1:nbPhiB,k) 
          enddo

          RW%RESIDU(1:nbPhiB) = RW%RESIDU(1:nbPhiB)*
     &                           abs(FaceJac2D(i))*A 

! COMPOSANTE B_1
!   POUR E_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 1
          LINDEX = BOffset + nbPhiB
          CINDEX = EOffset + 2*nbPhiE + n
          VINDEX = 2*nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*E(VINDEX)
     &      - RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceDDLE(3,n,i)

!   POUR E_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 1
          LINDEX = BOffset + nbPhiB
          CINDEX = EOffset + nbPhiE + n
          VINDEX = nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)*E(VINDEX)
     &      + RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)*FaceDDLE(2,n,i)

! COMPOSANTE B_2
!   POUR E_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + nbPhiB + 1
          LINDEX = BOffset + 2*nbPhiB
          CINDEX = EOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)*E(VINDEX)
     &      - RW%RESIDU(1:nbPhiB)*FaceNormal(i,3)*FaceDDLE(1,n,i)

!   POUR E_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + nbPhiB + 1
          LINDEX = BOffset + 2*nbPhiB
          CINDEX = EOffset + 2*nbPhiE + n
          VINDEX = 2*nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*E(VINDEX)
     &      + RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceDDLE(3,n,i)

! COMPOSANTE B_3
!   POUR E_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 2*nbPhiB + 1
          LINDEX = BOffset + 3*nbPhiB
          CINDEX = EOffset + nbPhiE + n
          VINDEX = nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*E(VINDEX)
     &      - RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceDDLE(2,n,i)

!   POUR E_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 2*nbPhiB + 1
          LINDEX = BOffset + 3*nbPhiB
          CINDEX = EOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*E(VINDEX)
     &      + RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceDDLE(1,n,i)

        enddo      

! COMPOSANTE DU FLUX POUR LE CHAMP MAGNETIQUE 
        do n = 1, nbPhiB
     
          call DZEROS(nbPhiB, RW%RESIDU(1:nbPhiB))
          do k = 1, nbQuad2D
!   INTEGRATION DE PhiE_j*PhiB_i
            RW%RESIDU(1:nbPhiB) = 
     &        RW%RESIDU(1:nbPhiB) +
     &        0.5d0*weight2D(k)*PhiB2D(i,n,k)*
     &        PhiB2D(i,1:nbPhiB,k) 
          enddo

          RW%RESIDU(1:nbPhiB) = RW%RESIDU(1:nbPhiB)*
     &                            abs(FaceJac2D(i))*A 

! COMPOSANTE B_1
!   POUR B_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 1
          LINDEX = BOffset + nbPhiB
          CINDEX = BOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*(FaceNormal(i,1)**2.0d0-1.0d0)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &     RW%RESIDU(1:nbPhiB)*(FaceNormal(i,1)**2.0d0-1.0d0)*B(VINDEX)
     &      - RW%RESIDU(1:nbPhiB)*(FaceNormal(i,1)**2.0d0-1.0d0)*
     &      FaceDDLB(1,n,i)
!   POUR B_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 1
          LINDEX = BOffset + nbPhiB
          CINDEX = BOffset + nbPhiB + n
          VINDEX = nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)*
     &      FaceDDLB(2,n,i)
!   POUR B_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 1
          LINDEX = BOffset + nbPhiB
          CINDEX = BOffset + 2*nbPhiB + n
          VINDEX = 2*nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)*
     &      FaceDDLB(3,n,i)

! COMPOSANTE B_2
!   POUR B_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + nbPhiB +1
          LINDEX = BOffset + 2*nbPhiB
          CINDEX = BOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,2)*
     &      FaceDDLB(1,n,i)

!   POUR B_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + nbPhiB +1
          LINDEX = BOffset + 2*nbPhiB
          CINDEX = BOffset + nbPhiB + n
          VINDEX = nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*(FaceNormal(i,2)**2.0d0-1.0d0)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*(FaceNormal(i,2)**2.0d0-1.0d0)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*(FaceNormal(i,2)**2.0d0-1.0d0)*
     &      FaceDDLB(2,n,i)

!   POUR B_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + nbPhiB +1
          LINDEX = BOffset + 2*nbPhiB
          CINDEX = BOffset + 2*nbPhiB + n
          VINDEX = 2*nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)*
     &      FaceDDLB(3,n,i)

! COMPOSANTE B_3
!   POUR B_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 2*nbPhiB +1
          LINDEX = BOffset + 3*nbPhiB
          CINDEX = BOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,1)*FaceNormal(i,3)*
     &      FaceDDLB(1,n,i)
!   POUR B_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 2*nbPhiB +1
          LINDEX = BOffset + 3*nbPhiB
          CINDEX = BOffset + nbPhiB + n
          VINDEX = nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*FaceNormal(i,2)*FaceNormal(i,3)*
     &      FaceDDLB(2,n,i)
!   POUR B_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = BOffset + 2*nbPhiB +1
          LINDEX = BOffset + 3*nbPhiB
          CINDEX = BOffset + 2*nbPhiB + n
          VINDEX = 2*nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiB)*(FaceNormal(i,3)**2.0d0-1.0d0)


          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiB)*(FaceNormal(i,3)**2.0d0-1.0d0)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiB)*(FaceNormal(i,3)**2.0d0-1.0d0)*
     &      FaceDDLB(3,n,i)

     
        enddo     
      enddo

      err = OK()
      return

      end subroutine EMNumFluxB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMNumFluxE
     &  (
     &  RW, ED, B, FaceDDLB, PhiB2D, nbPhiB, E, FaceDDLE, PhiE2D,  
     &  nbPhiE, A, EMrhok2D, EMmuk2D, elNbFace, FaceNormal, nbQuad2D,  
     &  weight2D, FaceJac2D, BndFace, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENTS
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: B
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLB
      double precision, dimension(:,:,:), intent(in)  :: PhiB2D
      integer, intent(in)                             :: nbPhiB
      double precision, dimension(:), intent(in)      :: E
      double precision, dimension(:,:,:), intent(in)  :: FaceDDLE
      double precision, dimension(:,:,:), intent(in)  :: PhiE2D
      integer, intent(in)                             :: nbPhiE
      double precision, intent(in)                    :: A      
      double precision, dimension(:,:), intent(in)    :: EMrhok2D      
      double precision, dimension(:,:), intent(in)    :: EMmuk2D
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      logical, dimension(:), intent(in)               :: BndFace
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err  

! VARIABLES
      integer                                     :: i 
      integer                                     :: n 
      integer                                     :: k 
      integer                                     :: LINDEX
      integer                                     :: CINDEX 
      integer                                     :: FINDEX
      integer                                     :: VINDEX
      integer                                     :: BOffset      = 0
      integer                                     :: EOffset      = 0  

! INITIALISATION
      BOffset = 0
      EOffset = 3*nbPhiB 

      do i = 1, elNbFace  

! COMPOSANTE DU FLUX POUR CHAMP MAGNETIQUE
        do n = 1, nbPhiB
   
          call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))
          do k = 1, nbQuad2D
!   INTEGRATION DE PhiE_j*PhiB_i
            RW%RESIDU(1:nbPhiE) = 
     &        RW%RESIDU(1:nbPhiE) +
     &        0.5d0*weight2D(k)*(EMrhok2D(i,k)/EMmuk2D(i,k))*
     &        PhiB2D(i,n,k)*PhiE2D(i,1:nbPhiE,k) 
          enddo

          RW%RESIDU(1:nbPhiE) = RW%RESIDU(1:nbPhiE)*
     &                              abs(FaceJac2D(i))*A 

! COMPOSANTE E_1
!   POUR B_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 1
          LINDEX = EOffset + nbPhiE
          CINDEX = BOffset + 2*nbPhiB + n
          VINDEX = 2*nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) -
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*B(VINDEX)
     &    + RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceDDLB(3,n,i)

!   POUR B_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 1
          LINDEX = EOffset + nbPhiE
          CINDEX = BOffset + nbPhiB + n
          VINDEX = nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)*FaceDDLB(2,n,i)

! COMPOSANTE E_2
!   POUR B_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + nbPhiE + 1
          LINDEX = EOffset + 2*nbPhiE
          CINDEX = BOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) -
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)*B(VINDEX)
     &    + RW%RESIDU(1:nbPhiE)*FaceNormal(i,3)*FaceDDLB(1,n,i)

!   POUR B_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + nbPhiE + 1
          LINDEX = EOffset + 2*nbPhiE
          CINDEX = BOffset + 2*nbPhiB + n
          VINDEX = 2*nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceDDLB(3,n,i)

! COMPOSANTE E_3
!   POUR B_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 2*nbPhiE + 1
          LINDEX = EOffset + 3*nbPhiE
          CINDEX = BOffset + nbPhiB + n
          VINDEX = nbPhiB + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) -
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*B(VINDEX)
     &    + RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceDDLB(2,n,i)

!   POUR B_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 2*nbPhiE + 1
          LINDEX = EOffset + 3*nbPhiE
          CINDEX = BOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &    elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*B(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceDDLB(1,n,i)
     
        enddo      

! COMPOSANTE DU FLUX POUR CHAMP ELECTRIQUE 
        do n = 1, nbPhiE
     
          call DZEROS(nbPhiE, RW%RESIDU(1:nbPhiE))
          do k = 1, nbQuad2D
!   INTEGRATION DE PhiE_j*PhiB_i
            RW%RESIDU(1:nbPhiE) = 
     &        RW%RESIDU(1:nbPhiE) +
     &        0.5d0*weight2D(k)*(EMrhok2D(i,k)/EMmuk2D(i,k))*
     &        PhiE2D(i,n,k)*PhiE2D(i,1:nbPhiE,k) 
          enddo

          RW%RESIDU(1:nbPhiE) = RW%RESIDU(1:nbPhiE)*
     &                              abs(FaceJac2D(i))*A 

! COMPOSANTE E_1
!   POUR E_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 1
          LINDEX = EOffset + nbPhiE
          CINDEX = EOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*(FaceNormal(i,1)**2.0d0-1.0d0)
       
          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*(FaceNormal(i,1)**2.0d0-1.0d0)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*(FaceNormal(i,1)**2.0d0-1.0d0)*
     &      FaceDDLE(1,n,i)
!   POUR E_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 1
          LINDEX = EOffset + nbPhiE
          CINDEX = EOffset + nbPhiE + n
          VINDEX = nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)*
     &      FaceDDLE(2,n,i)
!   POUR E_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 1
          LINDEX = EOffset + nbPhiE
          CINDEX = EOffset + 2*nbPhiE + n
          VINDEX = 2*nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)*
     &      FaceDDLE(3,n,i)

! COMPOSANTE E_2
!   POUR E_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + nbPhiE + 1
          LINDEX = EOffset + 2*nbPhiE
          CINDEX = EOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,2)*
     &      FaceDDLE(1,n,i)
!   POUR E_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + nbPhiE + 1
          LINDEX = EOffset + 2*nbPhiE
          CINDEX = EOffset + nbPhiE + n
          VINDEX = nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*(FaceNormal(i,2)**2.0d0-1.0d0)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*(FaceNormal(i,2)**2.0d0-1.0d0)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*(FaceNormal(i,2)**2.0d0-1.0d0)*
     &      FaceDDLE(2,n,i)
!   POUR E_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + nbPhiE + 1
          LINDEX = EOffset + 2*nbPhiE
          CINDEX = EOffset + 2*nbPhiE + n
          VINDEX = 2*nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)*
     &      FaceDDLE(3,n,i)

! COMPOSANTE E_3
!   POUR E_1
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 2*nbPhiE + 1
          LINDEX = EOffset + 3*nbPhiE
          CINDEX = EOffset + n
          VINDEX = n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,1)*FaceNormal(i,3)*
     &      FaceDDLE(1,n,i)
!   POUR E_2
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 2*nbPhiE + 1
          LINDEX = EOffset + 3*nbPhiE
          CINDEX = EOffset + nbPhiE + n
          VINDEX = nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*FaceNormal(i,2)*FaceNormal(i,3)*
     &      FaceDDLE(2,n,i)
!   POUR E_3
! AJOUT A LA MATRICE ELEMENTAIRE
          FINDEX = EOffset + 2*nbPhiE + 1
          LINDEX = EOffset + 3*nbPhiE
          CINDEX = EOffset + 2*nbPhiE + n
          VINDEX = 2*nbPhiE + n

          elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiE)*(FaceNormal(i,3)**2.0d0-1.0d0)

          elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &    RW%RESIDU(1:nbPhiE)*(FaceNormal(i,3)**2.0d0-1.0d0)*E(VINDEX)
     &    - RW%RESIDU(1:nbPhiE)*(FaceNormal(i,3)**2.0d0-1.0d0)*
     &      FaceDDLE(3,n,i)


        enddo   
      enddo

      err = OK()
      return

      end subroutine EMNumFluxE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EMForceDG
     &  (
     &  RW, ED, PhiB, nbPhiB, Forcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(EMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiB
      integer, intent(in)                             :: nbPhiB
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: BOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      BOffset = 0

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION DU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiB) = 0.0d0

      do k = 1, nbQuad
         do i =1, 3
            FINDEX = (i-1)*nbPhiB + 1
            LINDEX = (i-1)*nbPhiB + nbPhiB

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      Forcek(i,k)*weight(k)*PhiB(1:nbPhiB,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiB) = RW%RESIDU(1:3*nbPhiB)*ABS(jac)*A
      
      FINDEX = BOffset + 1
      LINDEX = BOffset + 3*nbPhiB
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                   + RW%RESIDU(1:3*nbPhiB)

      err = OK()
      return
      end subroutine EMForceDG
!======================================================================!
!                                                                      !
!======================================================================!
      end module ElectroMagResiduMod
