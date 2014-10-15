      module ServiceFunctionMod
      use IOStreamMod
      implicit none 

      contains
!======================================================================!
!                                                                      !
!======================================================================!
      character(10) function itoaF95(num)
      implicit none
! ARGUMENT(S)
      integer, intent(in)                       :: num

 ! VARIABLE(S)    
      character, dimension(10,1)                :: cNum         = ''
      character                                 :: ctmp         = ''
      character(1)                              :: csign        = ''

      integer                                   :: i            = 0
      integer                                   :: res          = 0
      integer                                   :: n            = 0
      integer                                   :: numCpy       = 0

! CONVERSION DU NOMBRE EN CHAINE DE CARACTERES
      if(num == 0) then
         itoaF95 = "0"
         return 
      endif 

      if(num > 0) then
         csign = ""
      else
         csign = "-"
      endif

      numCpy = abs(num)
      itoaF95 = ""

      cNum(1,1)="0"
      cNum(2,1)="1"
      cNum(3,1)="2"
      cNum(4,1)="3"
      cNum(5,1)="4"
      cNum(6,1)="5"
      cNum(7,1)="6"
      cNum(8,1)="7"
      cNum(9,1)="8"
      cNum(10,1)="9"

      n = 0

      do while(numCpy > 0)
         res = mod(numCpy,10)
         numCpy = (numCpy-res)/10
         n = n + 1
         itoaF95 = trim(itoaF95)//cNum(res+1,1)
      enddo

      do i = 1, n/2
         ctmp = itoaF95(i:i)
         itoaF95(i:i) = itoaF95(n-i+1:n-i+1) 
         itoaF95(n-i+1:n-i+1) = ctmp
      enddo

      itoaF95 = trim(csign)//trim(itoaF95)
      return
      end function  itoaF95
!======================================================================!
!                                                                      !
!======================================================================!
      character(len=3) function boolToChar(bool)
      implicit none 
! ARGUMENT
      logical, intent(in)                       :: bool
      
! CORPS DE LA FONCTION 
      boolToChar = 'NON'
      if(bool) boolToChar = 'OUI'
      
      return 
      end function boolToChar
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getIntRecl()
      implicit none
! VARIABLE
      integer                                   :: IOERR
      integer, parameter                        :: ARCH  = 64

! CALCUL DE LA TAILLE DE RECORD
      IOERR      = 1
      getIntRecl = 0

      do while(IOERR /= 0 .and. getIntRecl < ARCH)
         getIntRecl = getIntRecl+1 
         open
     &   (
     &   unit=10, recl=getIntRecl, access='direct', form='unformatted', 
     &   status='scratch'
     &   )
         write(10,rec=1,iostat=IOERR) getIntRecl
         close(10)
      enddo 

      return
      end function getIntRecl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine runtime(string, ti, tf)
! ARGUMENT(S)
      character(len=*), intent(in)              :: string
      double precision, intent(in)              :: ti
      double precision, intent(in)              :: tf

! VARIABLE(S)
      integer                                   :: T            = 0
      integer                                   :: mS           = 0
      integer                                   :: S            = 0
      integer                                   :: M            = 0
      integer                                   :: H            = 0
      integer                                   :: D            = 0
      character(len=40)                         :: buffer       = ''

! FORMATION DE LA CHAINE DE CARACTERES EN SORTIE
      buffer = trim(string)

      if(buffer /= '')then
         buffer = trim(buffer)//' :'
      else
         buffer = "Temps d'execution :"
      endif

! FORMATAGE DU TEMP DE CALCUL
      T  = DINT(1000*(tf-ti))
      mS = MOD(T, 1000)
      T  = (T - mS)/1000

      if(T == 0) then
         write(IOS_STDOUT,'(a,i0,a)') 
     &            trim(buffer)//' ',
     &             mS,'ms' 
         return
      endif 


      S  = MOD(T, 60)
      T  = (T - S)/60

      if(T == 0) then
         write(IOS_STDOUT,'(a,i0,a,1x,i0,a)') 
     &            trim(buffer)//' ',
     &             S,'s',  mS,'ms' 
         return
      endif 

      M  = MOD(T, 60)
      T  = (T - M)/60

      if(T == 0) then
         write(IOS_STDOUT,'(a,i0,a,1x,i0,a,1x,i0,a)') 
     &            trim(buffer)//' ',
     &             M,'m'  ,S,'s',  mS,'ms' 
         return
      endif 


      H  = MOD(T, 24)
      T  = (T - H)/24

      if(T == 0) then
         write(IOS_STDOUT,'(a,i0,a,1x,i0,a,1x,i0,a,1x,i0,a)') 
     &            trim(buffer)//' ',
     &             H,'h'  ,M,'m'  ,S,'s',  mS,'ms' 
         return
      endif

      D  = MOD(T, 365)
      T  = (T - D)/365

      if(T == 0) then
         write(IOS_STDOUT,'(a,i0,a,1x,i0,a,1x,i0,a,1x,i0,a,1x,i0,a)')
     &            trim(buffer)//' ',
     &             D,'d'  ,H,'h'  ,M,'m'  ,S,'s'  ,mS,'ms' 
      else

      write(IOS_STDOUT,
     &     '(a,i0,a,1x,i0,a,1x,i0,a,1x,i0,a,1x,i0,a,1x,i0,a)') 
     &            trim(buffer)//' ',
     &             T,'y'  ,D,'d'  ,H,'h'  , M,'m' ,S,'s',  mS,'ms' 
      endif

      return
      end subroutine runtime
!======================================================================!
!  DE WIKIPEDIA                                                        !
!======================================================================!
      subroutine ToUpper(str)
! ARGUMENTS
      character(len=*), intent(in out)          :: str
      
! VARIABLE
      integer                                   :: i
      
      integer                                   :: gap
      
! INITIALISATION
      gap = ichar('A') - ichar('a')      

! CORPS DE LA FONCTION 
      do i = 1, len(str)
         select case(str(i:i))
         case("a":"z")
            str(i:i) = achar(iachar(str(i:i))+gap)
         end select
      end do 
      
      end subroutine ToUpper
!======================================================================!
!  DE WIKIPEDIA                                                        !
!======================================================================! 
      subroutine ToLower(str)
! ARGUMENTS
      character(len=*), intent(in out)          :: str
      
! VARIABLE
      integer                                   :: i
      integer                                   :: gap
      
! INITIALISATION
      gap = ichar('a') - ichar('A')

! CORPS DE LA FONCTION 
      do i = 1, len(str)
         select case(str(i:i))
         case("A":"Z")
            str(i:i) = achar(iachar(str(i:i))+gap)
         end select
      end do  
      end subroutine ToLower
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NbOfZeros(n)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                       :: n
      
! CORPS DE LA FONCTION
      NbOfZeros = FLOOR(LOG10(1.0d0*n))
      return
      end function NbOfZeros      
!======================================================================!
!                                                                      !
!======================================================================!  
      end module ServiceFunctionMod
   