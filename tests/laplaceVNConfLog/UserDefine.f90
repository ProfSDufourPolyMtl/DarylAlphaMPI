      module UserDefineMod
      use ConstantMod
      implicit none 
!======================================================================!
! LES CONSTANTES                                                       !
!======================================================================!      
!       double precision, parameter, private      :: Q           = 0.4d0
!======================================================================!
! LES INTERFACES (POLYMORPHISME)                                       !
!======================================================================!
      interface Dirichlet
         module procedure NodalDirichlet, VectDirichlet
      end interface Dirichlet  
      
      interface InitialSolution
         module procedure NodalInitialSolution, VectInitialSolution
      end interface InitialSolution
      
      contains    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalDirichlet(var, tag, x, t, flag, ND)
      implicit none 

! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision                          :: ND

! INITIALISATION DES FLAGS
      flag = 0
      ND = 0.0d0

! CORPS DE LA FONCTION

! COTES PERP A X
      if(tag == 3 .or. tag == 4)then
         select case(var)
         case('U1')
            ND   = 0.0d0
            flag = 1

         case('U2')
            ND = 0.0d0 
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0
            
         case('L')
            ND = 0.0d0
            flag = 1
         end select
       endif 
       
! COTES PERP A Y
      if(tag == 1 .or. tag==2)then
         select case(var)
         case('U1')
            ND   = 0.0d0
            flag = 0

         case('U2')
            ND   = 0.0d0 
            flag = 1

         case('U3')
            ND = 0.0d0
            flag = 0
            
!          case('L')
!             ND = 0.0d0
!             flag = 1
         end select         
       endif 

! COTES PERP A Z
      if(tag == 5 .or. tag==6)then
         select case(var)
         case('U1')
            ND   = 0.0d0
            flag = 0

         case('U2')
            ND = 0.0d0 
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 1
            
         case('L')
            ND = 0.0d0
            flag = 1
         end select
      endif 
      
      if(var=='P' .and. abs(x(1) + 1.0d0) < 1.0d-10
     &            .and. abs(x(2) + 1.0d0) < 1.0d-10
     &            .and. abs(x(3) + 1.0d0) < 1.0d-10)then 
     
         ND   = 0.0d0
         flag = 1
       endif
	

      return
      end subroutine NodalDirichlet
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDirichlet(var, tag, x, t, flag, VD)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision, dimension(3)            :: VD
      
! VARIABLES
      double precision                          :: I0
      double precision                          :: R

! INITIALISATION DES FLAGS
      flag = 0
      VD   = 0.0d0
      
! DESSUS/DESSOUS
!       if(tag == 1 .or. tag==2)then
!          select case(var)
!           case('H')
!              VD = (/0.0d0,0.0d0,0.0d0/)
!              flag = 1
!           end select
!       endif 
      
! COTE
      if(tag==3 .or. tag==4 .or. tag==5 .or. tag==6)then 
         I0 = 1.0d0
         R  = x(1)*x(1) + x(3)*x(3)
         select case(var)
         case('H')
            VD = (/-x(3), 0.0d0, x(1)/)*I0/(2.0d0*CST_PI*R)
            flag = 1
         end select
       endif 
      
      return
      end subroutine VectDirichlet     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalInitialSolution(var,x,NIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision                          :: NIS

! VARIABLE(S)
      double precision                          :: r
      double precision                          :: RR 
      double precision                          :: UDeps = 0.25d0
      double precision                          :: Dist
      
! CORPS DE LA FONCTION      
      select case(var)
      case('U1')
         NIS = 0.0d0
      case('U2')
         NIS = 0.0d0
      case('U3')
         NIS = 0.0d0
      case('F1')  
! LA BULLE
         RR  = 0.5d0
         r   = DSQRT(x(1)**2.0d0 + x(2)**2.0d0 + x(3)**2.0d0)
 
         Dist = r - RR
! LE PLAN
!         Dist = x(2) - tan(CST_PI/36)*x(1)

         if(Dist > UDeps) then
            NIS = 1.0d0

         elseif(Dist < -UDeps)then
            NIS = 0.0d0
      
         else
            NIS  = 0.5d0*(Dist+UDeps)/UDeps
         endif   
      case default
         NIS = 0.0d0
      end select

      return
      end subroutine NodalInitialSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInitialSolution(var,x,VIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: VIS

! VARIABLE(S)
      double precision                          :: R
      
! CORPS DE LA FONCTION
      select case(var)
      case('H')
         VIS = (/0.0d0,0.0d0,0.0d0/)
      end select
      
      return
      end subroutine VectInitialSolution       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PeriodicCondition(tag, x, xT, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xT
      integer                                   :: flag

! NOTES:
! 1) FLAG = 0 => AUCUNE CONDITION PERIODIQUE N'EST IMPOSEE SUR LA 
!                FACE NUMETOTEE TAG
! 2) FLAG = 1 => UNE CONDITION PERIODIQUE EST IMPOSEE SUR LA FACE 
!                NUMETOTEE TAG. 
! 3) x EST UN POINT SUR LA SURFACE NUMETOTEE TAG xT DOIT CONTENIR LE 
!    POINT SUIVANT LE LOI DE PERIODICITE.
!    EX. :
!    SUPPOSONS QU'ON VEUILLE IMPOSER UNE CONDITION DE PERIODICITE AUX 
!    SURFACE 1 ET 2, LES EXTREMITES  D'UN CYLINDRE DE HAUTEUR H ORIENTE 
!    SELON Y. DANS CE CAS, SI X1 = (0,0,0) EST UN POINT SUR 1 ET 
!    X2 = (1 ,H,0) EST UN POINT SUR 2, LA FONCTION DOIT RETOURNEE :
!    POUR x=X1 ET TAG = 1, xT = (0,H,0) ET FLAG =1;
! OU
!    POUR x=X2 ET TAG = 2, xT = (1,0,0) ET FLAG =1.
!    
! ATTENTION!
! LES MAILLAGES DES SURFACES PERIODIQUES DOIVENT CORRESPONDRE 
! EXACTEMENT.

! INITIALISATION DES FLAGS
      flag = 0
      xT = x

      return
      end subroutine PeriodicCondition
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Debit(tag, t, N, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag
      
! NOTES:
! 1) LE DEBIT EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE DEBIT IMPOSE SUR CETTE SURFACE.
!    I => UN DEBIT EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Debit = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)
      
      return
      end function Debit
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Current(tag, t, N, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag
      
! NOTES:
! 1) LE COURRANT EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE COURRANT IMPOSE SUR CETTE SURFACE.
!    I => UN COURRANT EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Current = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)
      
!       if(tag==2)then 
!          flag     = 1
!          Current  = 0.3d0!*min(exp(10.d0*t)-1.0d0, 1.0d0)
!          N        = (/0.0d0, -1.0d0, 0.0d0/)    
!       endif

      return
      end function Current
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DirectionalCondition 
     &  (
     &  tag, x, t, N, flag
     &  )
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag

! INITIALISATION DES FLAGS
      flag = 0
      DirectionalCondition = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

      return
      end function DirectionalCondition
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FrictionCondition
     &  (
     &  tag, x, t, base, inv_alpha, beta, gamma, flag
     &  )
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      double precision, dimension(3,3)          :: base
      double precision                          :: inv_alpha
      double precision                          :: beta
      double precision                          :: gamma
      integer                                   :: flag

! LES CONDITIONS DE FRICTION SONT DES CONTRAINTES DE LA FORME :
!  2 MU GAMMA(U)*N + 1/ALPHA U = 0 DANS LA DIRECTION NORMALE.
!  2 MU GAMMA(U)*N +    BETA U = 0 DANS LE PLAN TANGENT A LA NORMALE.
!  
!  BASE  =  BASE ORTHONORMALE A LA SURFACE AU POINT X ET AU TEMPS T
!        = [N, S, T] OU N EST LA NORMALE ET S, T DES VECTEURS 
!                    ENGENDRANT LE PLAN TANGENT. (VECTEURS COLONNES EVIDEMMENT) 
!                    
! 
!  ALPHA =  COEFFICIENT DE PENETRATION (DIRECTION N)
!     INV_ALPHA -> INFINI => NON PENETRATION   (UTILISER DES DIRICHLET OU 
!                                               DES CONDITIONS DIRECTIONNELLES)
!     INV_ALPHA -> 0      => PENETRATION LIBRE (LAISSER LIBRE) 
!     
!  BETA  = COEFFICIENT DE FRICTION (DIRECTION S)
!     BETA -> 0      => CONDITION LIBRE (GLISSEMENT)(NE PA METTRE DE FRICTION)
!     BETA -> INFINI => CONDITION DE NON GLISSEMENT (UTILISER DIRICHLET)
!
!  GAMMA  = COEFFICIENT DE FRICTION (DIRECTION T)
!     GAMMA -> 0      => CONDITION LIBRE (GLISSEMENT)(NE PA METTRE DE FRICTION)
!     GAMMA -> INFINI => CONDITION DE NON GLISSEMENT (UTILISER DIRICHLET)
! 
!     REMARQUE : LES CONDITIONS INV_ALPHA = 0, BETA = 0 ET GAMMA = 0 
!                SONT ACCEPTEES. DANS CE CAS, LE CODE N'ASSEMBLE PAS LES 
!                PARTIES LIEES. 
!                
!     ATTENTION : AUCUNE GESTION DU TYPE INV_ALPHA = 0, BETA = 0 ET 
!                 GAMMA = 0 SIMULTANEMENT N'EST FAITE. ILS VOUS 
!                 INCOMBENT DE SAVOIR CE QUE VOUS FAITES.
!  
!  FLAG              = 0 PAS DE FRICTION
!  FLAG              = 1 FRICTION
!  
      
! INITIALISATION DES FLAGS
      flag      = 0
      
      inv_alpha = 0.0d0
      beta      = 0.0d0
      gamma     = 0.0d0
      
      base      = 0.0d0
      
      return
      end subroutine FrictionCondition 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine StokesExtForce(N, x, t, ExtForce)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:,:),intent(out) :: ExtForce
      
! VARIABLES
      integer                                      :: i 

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(1:3,i) = (/0.0d0, 0.0d0, 0.0d0/)
      enddo


      return
      end subroutine StokesExtForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HeatExtForce(N, x, t, ExtForce)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:),intent(out)   :: ExtForce
      
! VARIABLES
      integer                                      :: i 

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(i) = 0.0d0
      enddo


      return
      end subroutine HeatExtForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TransportExtForce(N, x, t, ExtForce)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:),intent(out)   :: ExtForce
      
! VARIABLES
      integer                                      :: i 

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(i) = 0.0d0
      enddo


      return
      end subroutine TransportExtForce      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MaxwellExtForce(N, x, t, ExtForce)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:,:),intent(out) :: ExtForce
      
! VARIABLES
      integer                                      :: i 

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(1:3,i) = (/0.0d0, 0.0d0, 0.0d0/)
      enddo


      return
      end subroutine MaxwellExtForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DarcyExtForce(N, x, t, ExtForce)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:),intent(out)   :: ExtForce
      
! VARIABLES
      integer                                      :: i 

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(i) = 0.0d0
      enddo


      return
      end subroutine DarcyExtForce
!======================================================================!
!                                                                      !
!======================================================================!
      function Gravity(t)
      implicit none 
! SORTIE 
      double precision, dimension(3)            :: Gravity

! ARGUMENT(S)
      double precision, intent(in)              :: t

! RETOURNER LE VECTEUR FORCE GRAVITATIONNELLE
      Gravity = (/0.0d0, -1.0d0, 0.0d0/)
      return
      end function Gravity
!======================================================================!
!                                                                      !
!======================================================================!
      function AngularVelocity(t)
      implicit none 
! SORTIE
      double precision, dimension(3)            :: AngularVelocity


! ARGUMENT(S)
      double precision, intent(in)              :: t

! RETOURNER LE VECTEUR FORCE
      AngularVelocity = (/0.0d0, 0.0d0, 0.0d0/)


      return
      end function AngularVelocity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicalQuantity(name,fluid,material,PQType,PQParam)
      implicit none 
! ARGUMENT
      character(len=*)                          :: name
      integer                                   :: fluid
      integer                                   :: material
      character(len=*)                          :: PQType
      double precision, dimension(:)            :: PQParam
      
! VARIABLES

! CORPS DE LA FONCTION 
      PQParam = 1.0d0
      PQType  = 'CONSTANT'
      
      select case(trim(name))
! LA VISCOSITE      
      ! LA VISCOSITE      
      case('FD_MU')
         select case(fluid)
         case(2)
           PQParam = 0.5d0
           PQType  = 'CONSTANT'
           
         case(1)
           PQParam = 1.0d0
           PQType  = 'CONSTANT'
         end select
         
! LA DENSITE
      case('FD_RHO')
         select case(fluid)
         case(2)
           PQParam = 1.0d0
           PQType  = 'CONSTANT'
           
         case(1)
           PQParam = 5.0d-1
           PQType  = 'CONSTANT'
         end select
!          PQParam = 1.0d0
         
! COEFFICIENT DE TENSION SUPERFICIELLE
      case('FD_GAMMA')
         PQParam = 1.0d0/4.0d0
         PQType  = 'CONSTANT'  
         
! CHALEUR SPECIFIQUE
      case('HT_CV')
         PQParam = 1.0d0
         PQType  = 'CONSTANT'
         
! CONDUCTIVITE THERMIQUE
      case('HT_CK')
         PQParam = 1.0d0
         PQType  = 'CONSTANT'
         
! LA PERMEABILITE
      case('EM_MU')
         PQParam = 1.0d0
         PQType  = 'CONSTANT'
         
! LA RESISTIVITE
      case('EM_RHO')
         select case(fluid)
         case(2)
           PQParam = 1.0d2
           PQType  = 'CONSTANT'
           
         case(1)
           PQParam = 1.0d1
           PQType  = 'CONSTANT'
         end select

! LA VISCOSITE ELASTIQUE
      case('FD_ETA')
         select case(fluid)
         case(2)
           PQParam = 0.5d0
           PQType  = 'CONSTANT'
           
         case(1)
           PQParam = 0.0d0
           PQType  = 'CONSTANT'
         end select

! LE TEMPS RELAXATION
      case('FD_LAMBDA')
         select case(fluid)
         case(2)
           PQParam = 1.0d0
           PQType  = 'CONSTANT'
           
         case(1)
           PQParam = 0.0d0
           PQType  = 'CONSTANT'
         end select
         
!          PQParam(1) = E0
!          PQParam(2) = Jc
!          PQParam(3) = r ENTRE 1 ET 100
!          PQParam(4) = rhoMin 
!          PQParam(5) = rhoMax 
!          PQType  = 'POWER_LAW'

      end select
      end subroutine PhysicalQuantity      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine UserDefVar(var, N, x, t, UDV)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                 :: var
      integer, intent(in)                          :: N
      double precision, dimension(:,:),intent(in)  :: x
      double precision, intent(in)                 :: t
      double precision, dimension(:),intent(out)   :: UDV
      
! VARIABLES
      integer                                      :: i
      
      UDV = 0.0d0
      
         
      end subroutine
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getnbInflowTag(err)
      implicit none
      integer, intent(out)                            :: err

      getnbInflowTag = 1

      end function getnbInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getInflowTag(inflowTag, nbInflowTag, err)
      implicit none
      integer, dimension(:), intent(inout)            :: inflowTag
      integer, intent(in)                             :: nbInflowTag
      integer, intent(out)                            :: err

! VARIABLES
! ATTENTION : LE DERNIER INFLOW TAG EST TOUJOURS A -10, CA EVITE DE  
!             FAIRE LA GESTION ENTRE VECTEUR ET SCALAIRE
      inflowTag(1) = 6
      inflowTag(2) = -10
 
      end subroutine getInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      end module UserDefineMod
