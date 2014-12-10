      module ConstantMod
! CE MODULE CONTIENT LES CONSTANTES PARTAGEES PAR TOUT LES MODULES
! ET NE DOIT RIEN CONTENIR D'AUTRE. IL NE DOIT PAS NON PLUS AVOIR UNE 
! SECTION CONTAINS.
      implicit none 
      integer, parameter                  :: CST_BUFFLEN       = 256
      double precision, parameter         :: CST_PI=3.1415926535897932d0
      double precision, parameter         :: CST_DU=1.0d-6
!      3846264338327950288419716939937510582097494d0
      end module ConstantMod