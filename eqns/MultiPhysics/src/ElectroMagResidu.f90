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
!                                                                      !
!======================================================================!
      end module ElectroMagResiduMod
