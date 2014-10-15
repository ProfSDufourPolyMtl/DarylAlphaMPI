      module ProjectionMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use BlasAddonsMod
      use HSL_MA57_DOUBLE
      use HSL_ZD11_double, Only : ZD11_type

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
! PROJECTION AU FORMAT ZD11 OU A VENIR
      type Projection
      private
! POUR LA PROJECTION
         type( ZD11_TYPE ), pointer             :: PROJ         =>NULL()
         type( MA57_FACTORS )                   :: factors 
         type( MA57_CONTROL )                   :: control
         type( MA57_AINFO )                     :: ainfo
         type( MA57_FINFO )                     :: finfo
         type( MA57_SINFO )                     :: sinfo

! VARIABLE POUR LE CONTROLE DE L'INITIALISATION
         logical                                :: INITIALIZED  =.false.
      end type Projection

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ProjectionInitialize(P, PROJ, err)
      implicit none 
! ARGUMENT(S)
      type(Projection), intent(inout)                        :: P
      type( ZD11_TYPE ), pointer                             :: PROJ
      integer, intent(out)                                   :: err

! VERIFICATION(S)
      if(P%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'ProjectionInitialize')
         return
      endif 

      if(PROJ%m <= 0 .or. PROJ%n <= 0)then
         err = EMPTY_ERR()
         call WriteErrMessage(err, 'ProjectionInitialize')
         return
      endif 

! INITIALISATION
      P%PROJ => PROJ

! FACTORISATION DE LA PROJECTION AVEC MA57
      call MA57_INITIALIZE(P%factors, P%control)

      P%control%sp       = IOS_STDOUT
      P%control%ldiag    = 2
      P%control%ordering = 4

      call MA57_ANALYSE(P%PROJ, P%factors, P%control, P%ainfo)
      err = P%ainfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'ProjectionInitialize')
         return
      endif

      call MA57_FACTORIZE(P%PROJ, P%factors, P%control, P%finfo)
      err = P%finfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'ProjectionInitialize')
         return
      endif

      P%INITIALIZED  = .true.

      err = OK()
      return
      end subroutine ProjectionInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  VectorProjection(P, v, Pv)
      implicit none 
! ARGUMENT(S)
      type(Projection), intent(inout)                 :: P
      double precision, dimension(:), intent(inout)   :: v
      double precision, dimension(:), intent(inout)   :: Pv

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         call WriteErrMessage(FAILURE(), 'VectorProjection')
         stop 
      endif 
      
! CALCUL DE LA PROJETION
      call DCOPY(P%PROJ%m, v, 1, Pv, 1)
      call MA57_SOLVE(P%PROJ, P%factors, Pv, P%control, P%sinfo)

!       call MA57_SOLVE(P%PROJ,P%factors,Pv,P%control,P%sinfo,v,10,1)
      if(P%finfo%flag /= 0)then
         call WriteErrMessage(FAILURE(), 'VectorProjection')
         return
      endif

      return
      end subroutine VectorProjection
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getProjectionDim(P)
      implicit none 
! ARGUMENT(S)
      type(Projection), intent(inout)                 :: P

      getProjectionDim = 0 
      if(P%INITIALIZED) getProjectionDim = P%PROJ%m
      return
      end function getProjectionDim
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isProjectionInitialize(P)
      implicit none 
! ARGUMENT(S)
      type(Projection), intent(in)              :: P

! LA REPONSE
      isProjectionInitialize = P%INITIALIZED
      return
      end function isProjectionInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  ProjectionFinalize(P, err)
      implicit none 
! ARGUMENT(S)
      type(Projection), intent(inout)           :: P
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! ON TERMINE MA57
      call MA57_FINALIZE(P%factors,P%control,err)

! ON DEREFERENCE LE POINTEUR
      nullify(P%PROJ)
      P%INITIALIZED  = .false.
      
      err = OK()
      return
      end subroutine ProjectionFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      end module ProjectionMod