      module IOStreamMod
      implicit none 
! CE MODULE EST UN MODULE DE CONSTANTE, IL NE DOIT PAS AVOIR DE 
! SECTION CONTAINS.
! PARAMETRES DE COMMUNICATION
      logical, parameter                  :: IOS_VERBOSE       = .true.
      logical, parameter                  :: IOS_STATISTICS    = .false.

! FLUX D'ENTREE-SORTIE STANDARD
      integer, parameter                  :: IOS_STDIN         = 5
      integer, parameter                  :: IOS_STDOUT        = 6

! IDENTIFIANTS DES FICHIERS D'ENTREE-SORTIE
      integer, parameter                  :: IOS_DATA          = 10
      integer, parameter                  :: IOS_RESTART       = 11
      integer, parameter                  :: IOS_GRAPH         = 12
      integer, parameter                  :: IOS_LOG           = 13
      integer, parameter                  :: IOS_IMATRIX       = 14
      integer, parameter                  :: IOS_OMATRIX       = 15
      integer, parameter                  :: IOS_MESH          = 16
      integer, parameter                  :: IOS_QUAD1D        = 17  
      integer, parameter                  :: IOS_QUAD2D        = 18
      integer, parameter                  :: IOS_QUAD3D        = 29
      integer, parameter                  :: IOS_COORD         = 20
      integer, parameter                  :: IOS_CONNECT       = 21
      integer, parameter                  :: IOS_VAR           = 22
      integer, parameter                  :: IOS_SOL           = 23  
      integer, parameter                  :: IOS_ACL           = 24
      integer, parameter                  :: IOS_MASS          = 25
      integer, parameter                  :: IOS_VOL           = 26

! NOMS DES FICHIERS D'ENTREE-SORTIE
      character(len=16), parameter :: IOS_DATAFILE  ='Daryl.data'
      character(len=16), parameter :: IOS_MESHFILE  ='Daryl.mesh'
      character(len=16), parameter :: IOS_LOGFILE   ='Daryl.log'
      character(len=16), parameter :: IOS_SOLFILE   ='Daryl.sol'
      character(len=32), parameter :: IOS_QUAD1DFILE=
     &                                './quad/Quadrature1D.dat'
      character(len=32), parameter :: IOS_QUAD2DFILE=
     &                                './quad/Quadrature2D.dat'
      character(len=32), parameter :: IOS_QUAD3DFILE=
     &                                './quad/Quadrature3D.dat'
      character(len=16), parameter :: IOS_ACLFILE   ='./sol/acloss.m'
      character(len=16), parameter :: IOS_MASSFILE  ='./sol/mass.m'
      character(len=16), parameter :: IOS_VOLFILE   ='./sol/vols.m'

      end module IOStreamMod
