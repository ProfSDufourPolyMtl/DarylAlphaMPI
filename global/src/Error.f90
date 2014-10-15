      module ErrorMod
      use IOStreamMod      
      implicit none
      contains
!======================================================================!
! LISTE DES CODES D'ERREURS                                            !
!======================================================================!
      subroutine WriteErrMessage(err,from,message)
! ARGUMENT
      integer, intent(in)                    :: err 
      character(len=*), intent(in)           :: from
      character(len=*), intent(in), optional :: message

! VARIABLE
      character(len=32), dimension(16)       :: ERROR_TYPE

! VERIFICATION
      if(err==0)return
      if(err<0)then
         write(IOS_STDOUT,"(a)") 
     &   "Message d'erreur provenant du module de gestion des erreurs." 
         write(IOS_STDOUT,"(a)") 
     &   "Code d'erreur inesistant"
         stop
      endif

! NOM DES ERREURS 
      ERROR_TYPE(1)  = 'FAILURE'
      ERROR_TYPE(2)  = 'MEMORY_ERR'
      ERROR_TYPE(3)  = 'LOGIC_ERR'
      ERROR_TYPE(4)  = 'RANGE_ERR'
      ERROR_TYPE(5)  = 'INVALID_ARG_ERR'
      ERROR_TYPE(6)  = 'DOMAIN_ERR'
      ERROR_TYPE(7)  = 'EMPTY_ERR'
      ERROR_TYPE(8)  = 'END_OF_FILE_ERR'
      ERROR_TYPE(9)  = 'FORMAT_ERR'
      ERROR_TYPE(10) = 'DIMENSION_ERR'
      ERROR_TYPE(11) = 'LENGTH_ERR'
      ERROR_TYPE(12) = 'DIVIDE_BY_ZERO_ERR'
      ERROR_TYPE(13) = 'BOOM_ERR'

! NOTE : LA LISTE DES ERREURS PRECEDENTES DEVRAIT RESTER AUSSI PETITE
!        QUE POSSIBLE. DE MON POINT DE VUE ELLE EST DEJA ASSEZ COMPLETE.
!        IL EST PREFERABLE D'IDENTIFIER LE TYPE D'ERREUR ET D'AJUSTER
!        LE MESSAGE D'ERREUR PLUTOT QUE D'AJOUTER DES TYPES D'ERREURS.
!        PLUS CETTE LISTE DEVIENDRA LONGUE PLUS CE SERA LE BORDEL DANS
!        LE CODE. ICI PEU C'EST MIEUX.
        
! ROUTINE
      write(IOS_STDOUT,"(a)")    "Erreur  : " // trim(ERROR_TYPE(err))
      write(IOS_STDOUT,"(a)")    "Origine : " // trim(from)   
      if(present(message)) then
         write(IOS_STDOUT,"(a)") "Message : " // trim(message)
      endif

! ON FORCE L'ARRET DU CODE. C'EST MECHANT, MAIS CA VA PLUS VITE.
      stop
      end subroutine WriteErrMessage 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteWarnMessage(from,message)
! ARGUMENT
      character(len=*), intent(in)           :: from
      character(len=*), intent(in), optional :: message
        
! ROUTINE
      write(IOS_STDOUT,"(a)")    "Attention! Danger!"
      write(IOS_STDOUT,"(a)")    "Origine : " // trim(from)   
      if(present(message)) then
         write(IOS_STDOUT,"(a)") "Message : " // trim(message)
      endif

      return
      end subroutine WriteWarnMessage 
!======================================================================!
!                                                                      !
!======================================================================!
      SUBROUTINE DOE(I)
      IMPLICIT NONE 
      INTEGER :: I
      WRITE(*,'(A,I0)') 'DOE # ',I
      END SUBROUTINE DOE
!======================================================================!
!                                                                      !
!======================================================================!
      integer function OK()  
      OK = 0 
      end function OK
!======================================================================!
!                                                                      !
!======================================================================!
      integer function FAILURE()
      FAILURE = 1 
      end function FAILURE
!======================================================================!
!                                                                      !
!======================================================================!
      integer function MEMORY_ERR() 
      MEMORY_ERR = 2
      end function MEMORY_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function LOGIC_ERR()
      LOGIC_ERR = 3
      end function LOGIC_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function RANGE_ERR()
      RANGE_ERR = 4
      end function RANGE_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function INVALID_ARG_ERR()
      INVALID_ARG_ERR = 5
      end function INVALID_ARG_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function DOMAIN_ERR()
      DOMAIN_ERR = 6
      end function DOMAIN_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function EMPTY_ERR()
      EMPTY_ERR = 7
      end function EMPTY_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function END_OF_FILE_ERR()
      END_OF_FILE_ERR = 8
      end function END_OF_FILE_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function FORMAT_ERR()
      FORMAT_ERR = 9
      end function FORMAT_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function DIMENSION_ERR()
      DIMENSION_ERR = 10
      end function DIMENSION_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function LENGTH_ERR()
      LENGTH_ERR = 11
      end function LENGTH_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function DIVIDE_BY_ZERO_ERR()
      DIVIDE_BY_ZERO_ERR = 12
      end function DIVIDE_BY_ZERO_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      integer function BOOM_ERR()
      BOOM_ERR = 13
      end function BOOM_ERR
!======================================================================!
!                                                                      !
!======================================================================!
      end module ErrorMod
