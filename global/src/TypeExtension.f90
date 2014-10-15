      module TypeExtensionMod
! DEFINITION DE CERTAINS TYPES (STRUCTURES DE DONNEES) GLOBAUX.
      implicit none 
      
! LISTE DE TABLEAU DE REEL
!======================================================================!
!                                                                      !
!======================================================================!
      type :: DoublePointer
         double precision, dimension(:), pointer   :: DP       => NULL()
      end type DoublePointer
!======================================================================!
!                                                                      !
!======================================================================!
      type :: IntegerPointer
         integer, dimension(:), pointer            :: IP       => NULL()
      end type IntegerPointer
!======================================================================!
!                                                                      !
!======================================================================!
      end module TypeExtensionMod
      
      