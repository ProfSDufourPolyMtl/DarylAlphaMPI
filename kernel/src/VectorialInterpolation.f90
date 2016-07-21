      module VectorialInterpolationMod
      use NodalInterpolationMod
      use ErrorMod    
      implicit none   
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------! 
! CONVENTION
      integer, dimension(2,6), parameter, private        :: edge = 
     &   reshape((/1,2,2,3,1,3,1,4,2,4,3,4/),[2,6])
          
      integer, dimension(3,4), parameter, private        :: face = 
     &   reshape((/1,2,3,1,2,4,2,3,4,1,3,4/),[3,4])
     
      integer, dimension(3,3), parameter, private        :: perm = 
     &   reshape((/1,2,3,2,3,1,3,1,2/),[3,3])
    
!       integer, dimension(4), parameter, private          :: sigF =
!      &   (/-1.0d0,1.0d0,1.0d0,-1.0d0/)
     
!       integer, dimension(3,6), parameter, private        :: perm = 
!      &   reshape((/1,2,3,2,3,1,3,1,2,1,3,2,2,1,3,3,2,1/),[3,6])

! VERSION SYLVESTER
      double precision, dimension(6),parameter, private  :: edgeLen = 
     &   (/1.0d0,1.0d0,1.0d0,1.0d0,1.0d0,1.0d0/) 
     
      double precision, dimension(4),parameter, private  :: faceArea = 
     &   (/2.0d0,2.0d0,2.0d0,2.0d0/)  !********************************!
     
! VERSION JIN
!       double precision, dimension(6),parameter, private  :: edgeLen = 
!      &   (/1.0d0,dsqrt(2.0d0),1.0d0,1.0d0,dsqrt(2.0d0),dsqrt(2.0d0)/)
     
!======================================================================!
! DONNEES GLOBALES PRIVEES DU MODULE                                   !
!======================================================================!
      type :: VectInterp
      private
      character(len=16)                            :: PsiType  = ''
      integer                                      :: nbPsi    = 0
      integer                                      :: PsiDeg   = 0
      integer                                      :: nbPoint  = 0
      integer                                      :: nbPoint0 = 0
      double precision, dimension(:,:,:), pointer  :: Psi      => NULL() 
      double precision, dimension(:,:,:), pointer  :: BkPsi    => NULL()
      double precision, dimension(:,:,:,:), pointer:: GradPsi  => NULL()
      double precision, dimension(:,:,:,:), pointer:: BkGradPsi=> NULL()
      double precision, dimension(:,:,:), pointer  :: CurlPsi  => NULL()
      double precision, dimension(:,:,:), pointer  :: BkCurlPsi=> NULL()
      
      type(NodalInterp)                            :: NI
      double precision, dimension(:,:), pointer    :: Phi      => NULL()       
      double precision, dimension(:,:,:), pointer  :: GradPhi  => NULL()
      double precision, dimension(:,:,:), pointer  :: BkGradPhi=> NULL()
      
! GESTION DE L'IVITIALISATION
      logical                                   :: INITIALIZED = .false.
      end type VectInterp     
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!   
      private                                   :: PsiToPhi

      contains  
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECI0(Phi, GradPhi, Psi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:), intent(out)   :: Psi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         Psi(k,1:3) = (Phi(edge(1,k))*GradPhi(edge(2,k),1:3) 
     &               - Phi(edge(2,k))*GradPhi(edge(1,k),1:3))
     &               * edgeLen(k)
      enddo      
      
      err = OK()
      return
      end subroutine NEDELECI0
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECI0Grad(Phi, GradPhi, GradPsi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:,:), intent(out) :: GradPsi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         do i = 1, 3
            GradPsi(k,i,i) = 0.0d0
            do j = i+1, 3
               GradPsi(k,i,j) = 
     &          (GradPhi(edge(1,k),j)*GradPhi(edge(2,k),i) 
     &         - GradPhi(edge(1,k),i)*GradPhi(edge(2,k),j))
     &         * edgeLen(k)
               GradPsi(k,j,i) = -GradPsi(k,i,j) 
            enddo
         enddo
      enddo       
      
      err = OK()
      return
      end subroutine NEDELECI0Grad      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECI0Curl(Phi, GradPhi, CurlPsi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:), intent(out)   :: CurlPsi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         CurlPsi(k,1) = 
     &          (GradPhi(edge(1,k),2)*GradPhi(edge(2,k),3) 
     &         - GradPhi(edge(1,k),3)*GradPhi(edge(2,k),2))*2.0d0
     &         * edgeLen(k)

         CurlPsi(k,2) = 
     &          (GradPhi(edge(1,k),1)*GradPhi(edge(2,k),3) 
     &         - GradPhi(edge(1,k),3)*GradPhi(edge(2,k),1))*(-2.0d0)
     &         * edgeLen(k)

         CurlPsi(k,3) = 
     &          (GradPhi(edge(1,k),1)*GradPhi(edge(2,k),2) 
     &         - GradPhi(edge(1,k),2)*GradPhi(edge(2,k),1))*2.0d0
     &         * edgeLen(k)
      enddo    
      
      
      err = OK()
      return
      end subroutine NEDELECI0Curl       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECII1(Phi, GradPhi, Psi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:), intent(out)   :: Psi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         Psi(k,1:3) = (Phi(edge(1,k))*GradPhi(edge(2,k),1:3) 
     &               - Phi(edge(2,k))*GradPhi(edge(1,k),1:3))
     &               * edgeLen(k)
      enddo      
      
      do k = 1,6
         Psi(6+k,1:3) = (Phi(edge(1,k))*GradPhi(edge(2,k),1:3) 
     &                 + Phi(edge(2,k))*GradPhi(edge(1,k),1:3))
     &                 * edgeLen(k)
      enddo   
      
      err = OK()
      return
      end subroutine NEDELECII1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECII1Grad(Phi, GradPhi, GradPsi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:,:), intent(out) :: GradPsi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         do i = 1, 3
            GradPsi(k,i,i) = 0.0d0
            do j = i+1, 3
               GradPsi(k,i,j) = 
     &          (GradPhi(edge(1,k),j)*GradPhi(edge(2,k),i) 
     &         - GradPhi(edge(1,k),i)*GradPhi(edge(2,k),j))
     &         * edgeLen(k)
               GradPsi(k,j,i) = -GradPsi(k,i,j) 
            enddo
         enddo
      enddo   
      
      do k = 1, 6
         do i = 1, 3
            GradPsi(6+k,i,i) =
     &         2.0d0*GradPhi(edge(1,k),i)*GradPhi(edge(2,k),i)
     &       * edgeLen(k)
            do j = i+1, 3
               GradPsi(6+k,i,j) = 
     &          (GradPhi(edge(1,k),j)*GradPhi(edge(2,k),i) 
     &         + GradPhi(edge(1,k),i)*GradPhi(edge(2,k),j))
     &         * edgeLen(k)
               GradPsi(k,j,i) = GradPsi(k,i,j) 
            enddo
         enddo
      enddo 
      
      err = OK()
      return
      end subroutine NEDELECII1Grad      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NEDELECII1Curl(Phi, GradPhi, CurlPsi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:), intent(out)   :: CurlPsi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: k
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 6
         CurlPsi(k,1) = 
     &          (GradPhi(edge(1,k),2)*GradPhi(edge(2,k),3) 
     &         - GradPhi(edge(1,k),3)*GradPhi(edge(2,k),2))*2.0d0
     &         * edgeLen(k)

         CurlPsi(k,2) = 
     &          (GradPhi(edge(1,k),1)*GradPhi(edge(2,k),3) 
     &         - GradPhi(edge(1,k),3)*GradPhi(edge(2,k),1))*(-2.0d0)
     &         * edgeLen(k)

         CurlPsi(k,3) = 
     &          (GradPhi(edge(1,k),1)*GradPhi(edge(2,k),2) 
     &         - GradPhi(edge(1,k),2)*GradPhi(edge(2,k),1))*2.0d0
     &         * edgeLen(k)
      enddo   
      
      do k = 1, 6
         CurlPsi(6+k,:) = 0.0d0
      enddo
      
      
      err = OK()
      return
      end subroutine NEDELECII1Curl  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RAVTHOM1(Phi, GradPhi, Psi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:), intent(out)   :: Psi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: m
      integer                                   :: n
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 4
         Psi(k,1:3) = 0.0d0
         do j = 1, 3
            l = face(perm(j,1),k)
            m = face(perm(j,2),k)
            n = face(perm(j,3),k)
           
            Psi(k,1) = Psi(k,1)+ Phi(l)*(GradPhi(m,2)*GradPhi(n,3)
     &                                 - GradPhi(m,3)*GradPhi(n,2))
     
            Psi(k,2) = Psi(k,2)+ Phi(l)*(GradPhi(m,3)*GradPhi(n,1)
     &                                 - GradPhi(m,1)*GradPhi(n,3))
     
            Psi(k,3) = Psi(k,3)+ Phi(l)*(GradPhi(m,1)*GradPhi(n,2)
     &                                 - GradPhi(m,2)*GradPhi(n,1))
         enddo 
         
      enddo      
      
      err = OK()
      return 
      end subroutine RAVTHOM1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RAVTHOM1Grad(Phi, GradPhi, GradPsi, err)
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: Phi
      double precision, dimension(:,:), intent(in)    :: GradPhi
      double precision, dimension(:,:,:), intent(out) :: GradPsi
      integer, intent(out)                            :: err
      
! VARIABLES 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: l
      integer                                   :: m
      integer                                   :: n
      
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
! CONSTRUCTION DE L'INTERPOLANT
      do k = 1, 4
         GradPsi(k,1:3,1:3) = 0.0d0
         do j = 1, 3
            l = face(perm(j,1),k)
            m = face(perm(j,2),k)
            n = face(perm(j,3),k)
            
            GradPsi(k,1,1) = GradPsi(k,1,1)
     &                     + GradPhi(l,1)*(GradPhi(m,2)*GradPhi(n,3)
     &                                   - GradPhi(m,3)*GradPhi(n,2))
          
            GradPsi(k,2,1) = GradPsi(k,2,1)
     &                     + GradPhi(l,1)*(GradPhi(m,3)*GradPhi(n,1)
     &                                   - GradPhi(m,1)*GradPhi(n,3))
     
            GradPsi(k,3,1) = GradPsi(k,3,1)
     &                     + GradPhi(l,1)*(GradPhi(m,1)*GradPhi(n,2)
     &                                   - GradPhi(m,2)*GradPhi(n,1)) 
     

            GradPsi(k,1,2) = GradPsi(k,1,2)
     &                     + GradPhi(l,2)*(GradPhi(m,2)*GradPhi(n,3)
     &                                   - GradPhi(m,3)*GradPhi(n,2))
          
            GradPsi(k,2,2) = GradPsi(k,2,2)
     &                     + GradPhi(l,2)*(GradPhi(m,3)*GradPhi(n,1)
     &                                   - GradPhi(m,1)*GradPhi(n,3))
     
            GradPsi(k,3,2) = GradPsi(k,3,2)
     &                     + GradPhi(l,2)*(GradPhi(m,1)*GradPhi(n,2)
     &                                   - GradPhi(m,2)*GradPhi(n,1)) 
     
     
            GradPsi(k,1,3) = GradPsi(k,1,3)
     &                     + GradPhi(l,3)*(GradPhi(m,2)*GradPhi(n,3)
     &                                   - GradPhi(m,3)*GradPhi(n,2))
          
            GradPsi(k,2,3) = GradPsi(k,2,3)
     &                     + GradPhi(l,3)*(GradPhi(m,3)*GradPhi(n,1)
     &                                   - GradPhi(m,1)*GradPhi(n,3))
     
            GradPsi(k,3,3) = GradPsi(k,3,3)
     &                     + GradPhi(l,3)*(GradPhi(m,1)*GradPhi(n,2)
     &                                   - GradPhi(m,2)*GradPhi(n,1))     
     
     
         enddo 
      enddo            
      err = OK()
      return 
      end subroutine RAVTHOM1Grad      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbPsi(PsiType, err)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: PsiType
      integer, intent(out)                      :: err

! VARIABLE(S)
      err = OK()
      select case(trim(PsiType))
      case('NEDELECI0')
         getNbPsi = 6

      case('NEDELECI0DG')
         getNbPsi = 6

      case('RAVTHOM1')
         getNbPsi = 4

      case default
         getNbPsi= 0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'getNbPsi')
      end select

      return
      end function getNbPsi
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getPsiDeg(PsiType, err)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: PsiType
      integer, intent(out)                      :: err

! VARIABLE(S)
      err = OK()
      select case(trim(PsiType))
      case('NEDELECI0')
         getPsiDeg = 1

      case('NEDELECI0DG')
         getPsiDeg = 1
         
      case('RAVTHOM1')
         getPsiDeg = 1

      case default
         getPsiDeg= 0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'getPsiDeg')
      end select

      return
      end function getPsiDeg      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbVI(VI)
      implicit none 
! ARGUMENT(S) 
      type(VectInterp), intent(in)                 :: VI
      
      getNbVI = VI%nbPsi
      return 
      end function getNbVI
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVIDeg(VI)
      implicit none
! ARGUMENT(S) 
      type(VectInterp), intent(inout)           :: VI
      
      getVIDeg = VI%PsiDeg
      return 
      end function   getVIDeg
!======================================================================!
!                                                                      !
!======================================================================!
      character(len=16) function getVIType(VI)
      implicit none 
! ARGUMENT(S) 
      type(VectInterp), intent(inout)           :: VI
      
      getVIType = trim(VI%PsiType)
      return 
      end function   getVIType     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newVI(VI, Point, nbPoint, PsiType, err)
      implicit none 
! ARGUMENT(S) 
      type(VectInterp), intent(inout)                       :: VI
      double precision, dimension(:,:), intent(in)          :: Point
      integer, intent(in)                                   :: nbPoint
      character(len=*), intent(in)                          :: PsiType
      integer, intent(out)                                  :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      character(len=16)                         :: NIType
      integer                                   :: nbPsi
      integer                                   :: nbPts
      
! IIVITIALISATION
      from = 'newVI'

! VERIFICATION 
      if(nbPoint < 1)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from, 'nbPoint < 1')
         return
      endif
      
! IDENTIFICATION DE L'INTERPOLANT NODAL NECESSAIRE A LA CONSTRUCTION 
      NIType = trim(PsiToPhi(PsiType))
      
! ALLOCATION
      nbPsi = getNbPsi(PsiType,err)
      if(err /= OK()) return 

      nbPts = nbPoint
      if(nbPoint == 1) nbPts = nbPoint + 1
      
      call newNI(VI%NI, Point, nbPoint, NIType, err)
      allocate(VI%Psi(nbPsi,3,nbPts), stat=err)
      if(err==0) allocate(VI%BkPsi(nbPsi,3,nbPts))
      if(err==0) allocate(VI%GradPsi(nbPsi,3,3,nbPts), stat=err)
      if(err==0) allocate(VI%BkGradPsi(nbPsi,3,3,nbPts), stat=err)
      if(err==0) allocate(VI%CurlPsi(nbPsi,3,nbPts),stat=err)
      if(err==0) allocate(VI%BkCurlPsi(nbPsi,3,nbPts),stat=err)      
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! IVITIALISATION
      VI%PsiType   = trim(PsiType)
      VI%nbPsi     = nbPsi
      VI%nbPoint   = nbPoint
      VI%nbPoint0  = nbPoint
      VI%PsiDeg    = getPsiDeg(PsiType,err)
      
      VI%INITIALIZED = .true.
      
      call evalVI(VI, Point, nbPoint, err)
      call evalVIGrad(VI, Point, nbPoint, err)
      call evalVICurl(VI, Point, nbPoint, err)
      
      err = OK()
      return
      end subroutine newVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine restrictVInbPoint(VI, nbPoint, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                       :: VI
      integer, intent(in)                                   :: nbPoint
      integer, intent(out)                                  :: err    
      
! VERIFICATION 
      if(nbPoint > VI%nbPoint0)then 
         err = DOMAIN_ERR()
         call 
     &   WriteErrMessage(err, 'restrictVInbPoint', 'nbPoint > nbPoint0')
         return
      endif
      
      VI%nbPoint = nbPoint
      
      call restrictNInbPoint(VI%NI,nbPoint,err)
      
      err = OK()
      return 
      end subroutine restrictVInbPoint
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine resetVInbPoint(VI, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                       :: VI
      integer, intent(out)                                  :: err    

!  REINITIALISATION     
      VI%nbPoint = VI%nbPoint0
      
      call resetNInbPoint(VI%NI,err)
      
      err = OK()
      return 
      end subroutine resetVInbPoint      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVI(VI, Psi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                       :: VI
      double precision,dimension(:,:,:),pointer,intent(out) :: Psi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getVI'
      message = ''
      nullify(Psi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      Psi => VI%Psi
      
      err = OK()
      return
      end subroutine getVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVIGrad(VI, GradPsi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                        :: VI
      double precision,dimension(:,:,:,:),pointer,intent(out):: GradPsi
      integer, intent(out)                                   :: err

! VARIABLE(S)
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getVIGrad'
      message = ''
      nullify(GradPsi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      GradPsi => VI%GradPsi
      
      err = OK()
      return
      end subroutine getVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVICurl(VI, CurlPsi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                        :: VI
      double precision,dimension(:,:,:),pointer,intent(out)  :: CurlPsi
      integer, intent(out)                                   :: err

! VARIABLE(S)
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getVICurl'
      message = ''
      nullify(CurlPsi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      CurlPsi => VI%CurlPsi
      
      err = OK()
      return
      end subroutine getVICurl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getBkVI(VI, BkPsi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                       :: VI
      double precision,dimension(:,:,:),pointer,intent(out) :: BkPsi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getBkVI'
      message = ''
      nullify(BkPsi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      BkPsi => VI%BkPsi
      
      err = OK()
      return
      end subroutine getBkVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getBkVIGrad(VI, BkGradPsi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                        :: VI
      double precision,dimension(:,:,:,:),pointer,intent(out)::BkGradPsi
      integer, intent(out)                                   :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getBkVIGrad'
      message = ''
      nullify(BkGradPsi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      BkGradPsi => VI%BkGradPsi
      
      err = OK()
      return
      end subroutine getBkVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getBkVICurl(VI, BkCurlPsi, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)                       :: VI
      double precision,dimension(:,:,:),pointer,intent(out) :: BkCurlPsi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! IVITIALISATION
      from    = 'getVICurl'
      message = ''
      nullify(BkCurlPsi)
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      BkCurlPsi => VI%BkCurlPsi
      
      err = OK()
      return
      end subroutine getBkVICurl 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkVI(VI, Bk, efSign, err)
      implicit none 
! ARGUMENTS
      type(VectInterp), intent(inout)                       :: VI
      double precision, dimension(:,:)                      :: Bk
      double precision, dimension(:)                        :: efSign
      integer, intent(out)                                  :: err      

! VARIABLE(S)
      integer                                   :: n            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkVI'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non initialise.'
         call WriteErrMessage(err, from, message)
         return
      endif         

! CORPS DE LA FONCTION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalBkNIGrad(VI%NI, Bk, err)      
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)      
         
         do n = 1, VI%nbPoint
            call NEDELECI0
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkPsi(:,:,n),err
     &      )
         enddo    
 
! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkPsi(n,:,:) = VI%BkPsi(n,:,:)*efSign(n)
         enddo 

      case('NEDELECI0DG')
         call evalBkNIGrad(VI%NI, Bk, err)      
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)      
         
         do n = 1, VI%nbPoint
            call NEDELECI0
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkPsi(:,:,n),err
     &      )
         enddo    
 
! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkPsi(n,:,:) = VI%BkPsi(n,:,:)*efSign(n)
         enddo 
         
      case('RAVTHOM1')
         call evalBkNIGrad(VI%NI, Bk, err)      
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)      
         
         do n = 1, VI%nbPoint
            call RAVTHOM1
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkPsi(:,:,n),err
     &      )
         enddo    

! ORIENTATION DES FONCTIONS TESTS
	       do n = 1, 4 
	         VI%BkPsi(n,:,:) = VI%BkPsi(n,:,:)*efSign(n)
	       enddo   
	 
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalBkVI')
         return
      end select      
      
      err = OK()
      return
      end subroutine evalBkVI  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkVIGrad(VI, Bk, efSign, err)
      implicit none 
! ARGUMENTS
      type(VectInterp), intent(inout)                       :: VI
      double precision, dimension(:,:)                      :: Bk
      double precision, dimension(:)                        :: efSign
      integer, intent(out)                                  :: err      

! VARIABLE(S)
      integer                                   :: n            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkNIGrad'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non initialise.'
         call WriteErrMessage(err, from, message)
         return
      endif         

! CORPS DE LA FONCTION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalBkNIGrad(VI%NI, Bk, err)
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)   
      
         do n = 1, VI%nbPoint
            call NEDELECI0Grad
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkGradPsi(:,:,:,n),err
     &      )
         enddo 

! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkGradPsi(n,:,:,:) = VI%BkGradPsi(n,:,:,:)*efSign(n)
         enddo    

      case('NEDELECI0DG')
         call evalBkNIGrad(VI%NI, Bk, err)
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)   
      
         do n = 1, VI%nbPoint
            call NEDELECI0Grad
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkGradPsi(:,:,:,n),err
     &      )
         enddo 

! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkGradPsi(n,:,:,:) = VI%BkGradPsi(n,:,:,:)*efSign(n)
         enddo    
         
      case('RAVTHOM1')
         call evalBkNIGrad(VI%NI, Bk, err)
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)   
      
         do n = 1, VI%nbPoint
            call RAVTHOM1Grad
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkGradPsi(:,:,:,n),err
     &      )
         enddo 
         
! ORIENTATION DES FONCTIONS TESTS
	       do n = 1, 4 
	         VI%BkGradPsi(n,:,:,:) = VI%BkGradPsi(n,:,:,:)*efSign(n)
	       enddo    
	
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalBkVIGrad')
         return
      end select
      
      err = OK()
      return
      end subroutine evalBkVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkVICurl(VI, Bk, efSign, err)
      implicit none 
! ARGUMENTS
      type(VectInterp), intent(inout)                       :: VI
      double precision, dimension(:,:)                      :: Bk
      double precision, dimension(:)                        :: efSign
      integer, intent(out)                                  :: err      

! VARIABLE(S)
      integer                                   :: n            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkVI'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif         

! CORPS DE LA FONCTION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalBkNIGrad(VI%NI, Bk, err)
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)   
      
         do n = 1, VI%nbPoint
            call NEDELECI0Curl
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkCurlPsi(:,:,n),err
     &      )
         enddo    
         
! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkCurlPsi(n,:,:) = VI%BkCurlPsi(n,:,:)*efSign(n)
         enddo  

      case('NEDELECI0DG')
         call evalBkNIGrad(VI%NI, Bk, err)
         call getNI(VI%NI, VI%Phi, err)
         call getBkNIGrad(VI%NI, VI%BkGradPhi, err)   
      
         do n = 1, VI%nbPoint
            call NEDELECI0Curl
     &      (
     &      VI%Phi(:,n),VI%BkGradPhi(:,:,n),VI%BkCurlPsi(:,:,n),err
     &      )
         enddo    
         
! ORIENTATION DES FONCTIONS TESTS
         do n = 1, 6 
            VI%BkCurlPsi(n,:,:) = VI%BkCurlPsi(n,:,:)*efSign(n)
         enddo  

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalBkVICurl')
         return
      end select
      
      err = OK()
      return
      end subroutine evalBkVICurl
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine evalBkVIAll(VI, Bk,  efSign, err)
!       implicit none 
! ! ARGUMENTS
!       type(VectInterp), intent(inout)                       :: VI
!       double precision, dimension(:,:)                      :: Bk
!       double precision, dimension(:)                        :: efSign
!       integer, intent(out)                                  :: err  
!       
! ! VARIABLE(S)
!       integer                                   :: n            = 0
!       character(len=CST_BUFFLEN)                :: from         = ''
!       character(len=CST_BUFFLEN)                :: message      = ''
!       
! ! EVALUATION
!       err = OK()
!       call evalBkVI(VI, Bk, efSign, err)
!       if(err == 0) call evalBkVIGrad(VI, Bk, efSign, err)
!       if(err == 0) call evalBkVICurl(VI, Bk, efSign, err)
!       
!       return
!       end subroutine evalBkVIAll
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalVI(VI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(VectInterp), intent(inout)                       :: VI
      double precision, dimension(:,:), intent(in)          :: Point
      integer, intent(in)                                   :: nbPoint
      integer, intent(out)                                  :: err 
      
! VARIABLE
      integer                                   :: n            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalVI'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > VI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif

! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)         
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%Psi(:,:,n),err
     &      )
         enddo

      case('NEDELECI0DG')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)         
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%Psi(:,:,n),err
     &      )
         enddo
         
      case('RAVTHOM1')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)         
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)

         do n = 1, nbPoint
            call RAVTHOM1
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%Psi(:,:,n),err
     &      )
         enddo         
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalVI')
         return
      end select

      err = OK()
      return
      end subroutine evalVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalVIGrad(VI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(VectInterp), intent(inout)                         :: VI
      double precision, dimension(:,:), intent(in)            :: Point
      integer, intent(in)                                     :: nbPoint
      integer, intent(out)                                    :: err 

! VARIABLE
      integer                                   :: n
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalVIGrad'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > VI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif

! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0Grad
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%GradPsi(:,:,:,n),err
     &      )
         enddo

      case('NEDELECI0DG')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0Grad
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%GradPsi(:,:,:,n),err
     &      )
         enddo
 
      case('RAVTHOM1')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call RAVTHOM1Grad
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%GradPsi(:,:,:,n),err
     &      )
         enddo 

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalVIGrad')
         return
      end select


      err = OK()
      return
      end subroutine evalVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalVICurl(VI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(VectInterp), intent(inout)                         :: VI
      double precision, dimension(:,:), intent(in)            :: Point
      integer, intent(in)                                     :: nbPoint
      integer, intent(out)                                    :: err 

! VARIABLE
      integer                                   :: n
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalVICurl'
      message = ''
      
! VERIFICATION
      if(.not. VI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > VI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif

! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(VI%PsiType))
      case('NEDELECI0')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0Curl
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%CurlPsi(:,:,n),err
     &      )
         enddo

      case('NEDELECI0DG')
         call evalNI(VI%NI, Point, nbPoint, err)
         call evalNIGrad(VI%NI, Point, nbPoint, err)
         call getNI(VI%NI, VI%Phi, err)
         call getNIGrad(VI%NI, VI%GradPhi, err)
         
         do n = 1, nbPoint
            call NEDELECI0Curl
     &      (
     &      VI%Phi(:,n),VI%GradPhi(:,:,n),VI%CurlPsi(:,:,n),err
     &      )
         enddo
      
      case('RAVTHOM1')
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalVICurl')
         return
      end select


      err = OK()
      return
      end subroutine evalVICurl
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine evalVIAll(VI, Point, nbPoint, err)
!       implicit none 
! ! ARGUMENT(S)     
!       type(VectInterp), intent(inout)                       :: VI
!       double precision, dimension(:,:), intent(in)          :: Point
!       integer, intent(in)                                   :: nbPoint
!       integer, intent(out)                                  :: err    
!       
! ! EVALUATION
!       err = OK()
!       call evalVI(VI, Point, nbPoint, err)
!       if(err == 0) call evalVIGrad(VI, Point, nbPoint, err)
!       if(err == 0) call evalVICurl(VI, Point, nbPoint, err)
!       
!       return 
!       end subroutine evalVIAll      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delVI(VI, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(inout)              :: VI
      integer, intent(out)                         :: err 

! DESALLOCATION ET REIVITIALISATION
      VI%PsiType = ''
      VI%nbPsi   = 0
      VI%PsiDeg  = 0
      VI%nbPoint = 0
      
      call delNI(VI%NI, err)
      
      if(associated(VI%Psi))        deallocate(VI%Psi)
      if(associated(VI%BkPsi))      deallocate(VI%BkPsi)
      if(associated(VI%GradPsi))    deallocate(VI%GradPsi)
      if(associated(VI%BkGradPsi))  deallocate(VI%BkGradPsi)
      if(associated(VI%CurlPsi))    deallocate(VI%CurlPsi)
      if(associated(VI%BkCurlPsi))  deallocate(VI%BkCurlPsi)
      
      nullify(VI%Psi)
      nullify(VI%BkPsi)
      nullify(VI%GradPsi)
      nullify(VI%BkGradPsi)
      nullify(VI%CurlPsi)
      nullify(VI%BkCurlPsi)
      nullify(VI%Phi)
      nullify(VI%GradPhi)
      nullify(VI%BkGradPhi)

      VI%INITIALIZED = .false.
      
      err = OK()
      return
      end subroutine delVI
!======================================================================!
!                                                                      !
!======================================================================!     
      character(len=16) function PsiToPhi(PsiType)
      implicit none 
! ARGUMENTS
      character(len=*)                          :: PsiType

! "CONVERSION"
      select case(trim(PsiType))
      case('NEDELECI0')
         PsiToPhi = 'P1LAGR'

      case('NEDELECI0DG')
         PsiToPhi = 'P1LAGR'
      
      case('RAVTHOM1')
         PsiToPhi = 'P1LAGR'
      
      case default 
         PsiToPhi = ''
      end select
      return
      end function PsiToPhi       
!======================================================================!
!                                                                      !
!======================================================================!
!                                                                      !
!                 FONCTIONS D'INTERPOLATION NODALE                     ! 
!                                                                      !
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpVI(VI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! IVITIALISATION
      G(1:3,1:VI%nbPoint) = 0.0d0

! CALCUL DE G
      do i = 1, VI%nbPsi
         G(1:3,1:VI%nbPoint) = G(1:3,1:VI%nbPoint) 
     &                       + C(i)*VI%Psi(i,1:3,1:VI%nbPoint) 
      enddo
 
      err = OK()
      return
      end subroutine InterpVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpVIGrad(VI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                   :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! evalVIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      GradG(1:3,1:3,1:VI%nbPoint) = 0.0d0

      do i = 1, VI%nbPsi
         GradG(1:3,1:3,1:VI%nbPoint) = GradG(1:3,1:3,1:VI%nbPoint) +
     &   C(i)*VI%GradPsi(i,1:3,1:3,1:VI%nbPoint)
      enddo 

      err = OK()
      return
      end subroutine InterpVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpVICurl(VI, C, CurlG, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: CurlG
      integer, intent(out)                            :: err

! VARIABLE 
      integer                                   :: i
      
! evalVIUATION dG CurlSIEN
      CurlG(1:3,1:VI%nbPoint) = 0.0d0
      do i = 1, VI%nbPsi
         CurlG(1:3,1:VI%nbPoint) = CurlG(1:3,1:VI%nbPoint) 
     &                           + C(i)*VI%CurlPsi(i,1:3,1:VI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine InterpVICurl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftVI(VI, dG, G, n, k, GdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftVI')
         return
      endif 
      
! TRANSLATION DE G
! CHOIX DE LA COMPOSANTE A VARIER 
      GdG(1:3) = G(1:3) + dG*VI%Psi(n,1:3,k)

      err = OK()
      return
      end subroutine ShiftVI  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftVIGrad(VI, dG, GradG, n, k, GradGdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GradGdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftVIGrad')
         return
      endif 
      
! CALCGL DE LA VARIATION DG GRADIENT
      GradGdG(1:3,1:3) = GradG(1:3,1:3) + VI%GradPsi(n,1:3,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftVICurl(VI, dG, CurlG, n, k, CurlGdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: CurlG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: CurlGdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftVICurl')
         return
      endif 
      
! CALCGL DE LA VARIATION DG GRADIENT
      CurlGdG(1:3) = CurlG(1:3) + VI%CurlPsi(n,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftVICurl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkVI(VI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! IVITIALISATION
      G(1:3,1:VI%nbPoint) = 0.0d0

! CALCUL DE G
      do i = 1, VI%nbPsi
         G(1:3,1:VI%nbPoint) = G(1:3,1:VI%nbPoint) 
     &                       + C(i)*VI%BkPsi(i,1:3,1:VI%nbPoint) 
      enddo
 
      err = OK()
      return
      end subroutine InterpBkVI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkVIGrad(VI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! EVALUIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      GradG(1:3,1:3,1:VI%nbPoint) = 0.0d0

      do i = 1, VI%nbPsi
         GradG(1:3,1:3,1:VI%nbPoint) = GradG(1:3,1:3,1:VI%nbPoint) +
     &   C(i)*VI%BkGradPsi(i,1:3,1:3,1:VI%nbPoint)
      enddo 

      err = OK()
      return
      end subroutine InterpBkVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkVICurl(VI, C, CurlG, err)
      implicit none 
! ARGUMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: CurlG
      integer, intent(out)                            :: err

! VARIABLE 
      integer                                   :: i
      
! EVALUIUATION dG CurlSIEN
      CurlG(1:3,1:VI%nbPoint) = 0.0d0
      do i = 1, VI%nbPsi
         CurlG(1:3,1:VI%nbPoint) = CurlG(1:3,1:VI%nbPoint)  
     &                           + C(i)*VI%BkCurlPsi(i,1:3,1:VI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine InterpBkVICurl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftBkVI(VI, dG, G, n, k, GdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftBkVI')
         return
      endif
      
! TRANSLATION DE G
! CHOIX DE LA COMPOSANTE A VARIER 
      GdG(1:3) = G(1:3) + dG*VI%BkPsi(n,1:3,k)

      err = OK()
      return
      end subroutine ShiftBkVI  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftBkVIGrad(VI, dG, GradG, n, k, GradGdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GradGdG
      integer, intent(out)                            :: err  
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftBkVIGrad')
         return
      endif
      
! CALCGL DE LA VARIATION DG GRADIENT
      GradGdG(1:3,1:3) = GradG(1:3,1:3) + VI%BkGradPsi(n,1:3,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftBkVIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftBkVICurl(VI, dG, CurlG, n, k, CurlGdG, err)
      implicit none 
! ARGGMENT(S)
      type(VectInterp), intent(in)                    :: VI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: CurlG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: CurlGdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > VI%nbPsi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftBkVICurl')
         return
      endif
      
! CALCGL DE LA VARIATION DG GRADIENT
      CurlGdG(1:3) = CurlG(1:3) + VI%BkCurlPsi(n,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftBkVICurl
!======================================================================!
!                                                                      !
!======================================================================!
      end module VectorialInterpolationMod