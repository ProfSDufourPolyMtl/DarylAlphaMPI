      module UserDefineMod
      use ConstantMod
      implicit none 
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
      double precision                          :: lambda
      double precision                          :: eta

      double precision                          :: a 

! INITIALISATION DES FLAGS
      flag = 0
      ND = 0.0d0
      lambda = 1.0d0
      eta    = 1.0d0 
      a = CST_PI*x(1)*x(2)*x(3)
! CORPS DE LA FONCTION

! ENTREE
      if(tag == 3 ) then
         select case(var)
         case('H1')
            ND = sin(3.0d0*a)*exp(-t)
            flag = 1

         case('H2')
            ND = cos(2.0d0*a)*exp(-t)
            flag = 1

         case('H3')
            ND = sin(2.0d0*a)*exp(-t)
            flag = 1

         case('E1')
            ND = (2.0d0*CST_PI*x(1)*x(3)*cos(2.0d0*a)+
     &        2.0d0*CST_PI*x(1)*x(2)*sin(2.0d0*a))*exp(-t)
            flag = 1

         case('E2')
            ND = (3.0d0*CST_PI*x(1)*x(2)*cos(3.0d0*a)-
     &        2.0d0*CST_PI*x(2)*x(3)*cos(2.0d0*a))*exp(-t)
            flag = 1

         case('E3')
            ND = (-2.0d0*CST_PI*x(2)*x(3)*sin(2.0d0*a)-
     &        3.0d0*CST_PI*x(1)*x(3)*cos(3.0d0*a))*exp(-t)
            flag = 1
         end select
      endif 

! SORTIE
      if(tag == 4)then
         select case(var)
         case('H1')
            ND = sin(3.0d0*a)*exp(-t)
            flag = 1

         case('H2')
            ND = cos(2.0d0*a)*exp(-t)
            flag = 1

         case('H3')
            ND = sin(2.0d0*a)*exp(-t)
            flag = 1

         case('E1')
            ND = (2.0d0*CST_PI*x(1)*x(3)*cos(2.0d0*a)+
     &        2.0d0*CST_PI*x(1)*x(2)*sin(2.0d0*a))*exp(-t)
            flag = 1

         case('E2')
            ND = (3.0d0*CST_PI*x(1)*x(2)*cos(3.0d0*a)-
     &        2.0d0*CST_PI*x(2)*x(3)*cos(2.0d0*a))*exp(-t)
            flag = 1

         case('E3')
            ND = (-2.0d0*CST_PI*x(2)*x(3)*sin(2.0d0*a)-
     &        3.0d0*CST_PI*x(1)*x(3)*cos(3.0d0*a))*exp(-t)
            flag = 1
         end select
       endif 

! DESSUS/DESSOUS
      if(tag == 2 .or. tag == 1)then
         select case(var)
         case('H1')
            ND = sin(3.0d0*a)*exp(-t)
            flag = 1

         case('H2')
            ND = cos(2.0d0*a)*exp(-t)
            flag = 1

         case('H3')
            ND = sin(2.0d0*a)*exp(-t)
            flag = 1

         case('E1')
            ND = (2.0d0*CST_PI*x(1)*x(3)*cos(2.0d0*a)+
     &        2.0d0*CST_PI*x(1)*x(2)*sin(2.0d0*a))*exp(-t)
            flag = 1

         case('E2')
            ND = (3.0d0*CST_PI*x(1)*x(2)*cos(3.0d0*a)-
     &        2.0d0*CST_PI*x(2)*x(3)*cos(2.0d0*a))*exp(-t)
            flag = 1

         case('E3')
            ND = (-2.0d0*CST_PI*x(2)*x(3)*sin(2.0d0*a)-
     &        3.0d0*CST_PI*x(1)*x(3)*cos(3.0d0*a))*exp(-t)
            flag = 1
         end select
      endif 

! COTES
      if(tag == 5 .or. tag == 6) then
         select case(var)
         case('H1')
            ND = sin(3.0d0*a)*exp(-t)
            flag = 1

         case('H2')
            ND = cos(2.0d0*a)*exp(-t)
            flag = 1

         case('H3')
            ND = sin(2.0d0*a)*exp(-t)
            flag = 1

         case('E1')
            ND = (2.0d0*CST_PI*x(1)*x(3)*cos(2.0d0*a)+
     &        2.0d0*CST_PI*x(1)*x(2)*sin(2.0d0*a))*exp(-t)
            flag = 1

         case('E2')
            ND = (3.0d0*CST_PI*x(1)*x(2)*cos(3.0d0*a)-
     &        2.0d0*CST_PI*x(2)*x(3)*cos(2.0d0*a))*exp(-t)
            flag = 1

         case('E3')
            ND = (-2.0d0*CST_PI*x(2)*x(3)*sin(2.0d0*a)-
     &        3.0d0*CST_PI*x(1)*x(3)*cos(3.0d0*a))*exp(-t)
            flag = 1

         end select
      endif

      return
      end subroutine NodalDirichlet
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Neumann(var, x, t, CN, tag, flag)
      implicit none 
! ARGUMENT(S)
      character(len=*)                             :: var
      double precision, dimension(3),intent(in)    :: x
      double precision, intent(in)                 :: t
      double precision, intent(out)                :: CN
      integer, intent(in)                          :: tag
      integer                                      :: flag

! NOTES:
! 1) LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE
! 2) LES CONDITIONS NE SONT APPLICABLES QUE SUR L'EQUATION DE CHALEUR POUR L'INSTANT
!    EN UTILISANT var = 'T' (S'INSPIRER DES COND DE DIRICHLET)
! 3) ATTENTION A NE PAS IMPOSER UNE CONDITION DE NEUMANN AU MEME ENDROIT
!    QU'UNE CONDITION DE DIRICHLET (PAS DE USER DAMAGE CONTROL ENCORE...)
! 4) ICI LE FLAG PERMET D'IDENTIFIER LA PRESENCE D'UNE CONDITION.
!    0 => PAS DE CONDITION IMPOSEE SUR CETTE SURFACE.
!    1 => UNE CONDITION EST IMPOSEE SUR CETTE SURFACE.
! 5) POUR L'ADIM, LE MEME COEF QUE POUR LE TERME DE DIFFUSION EST UTILISE. 
!    DONC, ON DOIT ECRIRE LA CONDITION AVEC LES MEME UNITES QUE LE TERME DE DIFFUSION

! INITIALISATION DES FLAGS
      CN = 0.0d0
      flag = 0
      
      return
      end subroutine Neumann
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

! INITIALISATION DES FLAGS
      flag = 0
      VD   = 0.0d0
      if(tag==1 .or. tag==2 .or. tag==3 .or. tag==4 .or. tag==5
     & .or.  tag==6)then
         select case(var)
         case('H')
            VD   = 
     & (/
     &  (x(2)**2.0d0+x(3)**2.0d0)*exp(-t),
     &  (x(1)**2.0d0+x(3)**2.0d0)*exp(-t),
     &  (x(1)**2.0d0+x(2)**2.0d0)*exp(-t)/)

!      &  x(2),
!      &  x(1),
!      &  0.0d0/)
!      & (/
!      &  sin(3.0d0*CST_PI*(x(2)+x(3))),
!      &  cos(2.0d0*CST_PI*(x(1)+x(3))),
!      &  sin(CST_PI*(x(1)+x(2)))/)
            flag = 1
         case('E')
            VD   = 
     & (/
     &   2.0d0*(x(2)-x(3))*exp(-t),
     &   2.0d0*(x(3)-x(1))*exp(-t),
     &   2.0d0*(x(1)-x(2))*exp(-t)
     &  /)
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
      double precision                          :: a 

      a = CST_PI*x(1)*x(2)*x(3)
      
! CORPS DE LA FONCTION      
      select case(var)
         case('H1')
            NIS = sin(3.0d0*a)

         case('H2')
            NIS = cos(2.0d0*a)

         case('H3')
            NIS = sin(2.0d0*a)

         case('E1')
            NIS = (2.0d0*CST_PI*x(1)*x(3)*cos(2.0d0*a)+
     &        2.0d0*CST_PI*x(1)*x(2)*sin(2.0d0*a))

         case('E2')
            NIS = (3.0d0*CST_PI*x(1)*x(2)*cos(3.0d0*a)-
     &        2.0d0*CST_PI*x(2)*x(3)*cos(2.0d0*a))
         

         case('E3')
            NIS = (-2.0d0*CST_PI*x(2)*x(3)*sin(2.0d0*a)-
     &        3.0d0*CST_PI*x(1)*x(3)*cos(3.0d0*a))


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
      VIS = 0.0d0
      select case(var)
         case('H')
            VIS = 
     & (/
     &  (x(2)**2.0d0+x(3)**2.0d0),
     &  (x(1)**2.0d0+x(3)**2.0d0),
     &  (x(1)**2.0d0+x(2)**2.0d0)/)
!      & (/
!      &  0.0d0,
!      &  0.0d0,
!      &  0.0d0/)
!      & (/
!      &  sin(3.0d0*CST_PI*x(2)),cos(2.0d0*CST_PI*x(1)),
!      &  0.0d0/)
         case('E')
            VIS = 
     & (/
     &   2.0d0*(x(2)-x(3)),
     &   2.0d0*(x(3)-x(1)),
     &  2.0d0*(x(1)-x(2))
     &  /)

      case default
         VIS = 0.0d0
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
         ExtForce(1:3,i) = 
     &                  (/2.0d0*x(1,i)-2.0d0*exp(x(2,i)), 0.0d0, 0.0d0/)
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
      double precision                             :: a 
      double precision                             :: b 
      double precision                             :: c 
      double precision                             :: d 
      double precision                             :: e 
      double precision                             :: f 
      double precision                             :: g 
      double precision                             :: h
      double precision                             :: m
      double precision                             :: j
      double precision                             :: k 
      double precision                             :: l

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR

! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

! RETOURNER LA FORCE EVALUEE AU N POINTS x ET AU TEMPS t
      do i = 1, N
         ExtForce(1:3,i) =     (/
     &  (-(x(2,i)**2.0d0+x(3,i)**2.0d0)-4.0d0)*exp(-t),
     &  (-(x(1,i)**2.0d0+x(3,i)**2.0d0)-4.0d0)*exp(-t),
     &  (-(x(1,i)**2.0d0+x(2,i)**2.0d0)-4.0d0)*exp(-t)/)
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
      Gravity = (/0.0d0, 0.0d0, 0.0d0/)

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
      case('FD_MU')
         PQParam = 1.0d0
         PQType  = 'CONSTANT'
         
!          PQParam(1) = eta0 
!          PQParam(2) = r    
!          PQType  = 'POWER_LAW'

!          PQParam(1) = eta0 
!          PQParam(2) = etaInf
!          PQParam(3) = lambda
!          PQParam(4) = r 
!          PQParam(5) = s 
!          PQType  = 'CARREAU-YASUDA'
         
! LA DENSITE
      case('FD_RHO')
         PQParam = 1.0d0
         PQType  = 'CONSTANT'
         
! COEFFICIENT DE TENSION SUPERFICIELLE
      case('FD_GAMMA')
         PQParam = 1.0d0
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
         PQParam = 1.0d0!4.0D-7*CST_PI
         PQType  = 'CONSTANT'
         
! LA RESISTIVITE
      case('EM_RHO')
         PQParam = 1.0d0! 1.7d-80
         PQType  = 'CONSTANT'
         
!          PQParam(1) = E0
!          PQParam(2) = Jc
!          PQParam(3) = r ENTRE 1 ET 100
!          PQParam(4) = rhoMin 
!          PQParam(5) = rhoMax 
!          PQType  = 'POWER_LAW'

! LA VISCOSITE ELASTIQUE
      case('FD_ETA')
         PQParam = 1.0d0 
         PQType  = 'CONSTANT'

! LE TEMPS RELAXATION
      case('FD_LAMBDA')
         PQParam = 1.0d0 
         PQType  = 'CONSTANT'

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
      select case(trim(var))
      case('U1')
         do i = 1, N
            UDV(i) = 0.0d0
         enddo
         
      case('U2')
         do i = 1, N
            UDV(i) = 0.0d0
         enddo

      case('U3')
         do i = 1, N
            UDV(i) = 0.0d0
         enddo
      end select
      return
      end subroutine
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getnbInflowTag(err)
      implicit none
      integer, intent(out)                            :: err

      getnbInflowTag = 6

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
      inflowTag(1) = 1
      inflowTag(2) = 2
      inflowTag(3) = 3
      inflowTag(4) = 4
      inflowTag(5) = 5
      inflowTag(6) = 6
      inflowTag(7) = -10
 
      end subroutine getInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      end module UserDefineMod
