      module TransformMod
      use ErrorMod
      implicit none 

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BkMat(vertex, Bk, jac, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:,:), intent(out)   :: Bk
      double precision, intent(out)                   :: jac 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      double precision                          :: invJac
      double precision, dimension(3,3)          :: DT

! CALCUL DE LA MATRICE DE CHANGEMENT DE BASE
! COEFFICIENTS DE LA DERIVEE  DE LA TRANSFORMATION 
      DT(:,1) = vertex(:,2) - vertex(:,1)
      DT(:,2) = vertex(:,3) - vertex(:,1)
      DT(:,3) = vertex(:,4) - vertex(:,1)

! CALCUL DU JACOBIEN
      jac    = DT(1,1)*(DT(2,2)*DT(3,3) - DT(3,2)*DT(2,3)) -
     &         DT(1,2)*(DT(2,1)*DT(3,3) - DT(3,1)*DT(2,3)) +
     &         DT(1,3)*(DT(2,1)*DT(3,2) - DT(3,1)*DT(2,2))

      invJac = 1.0d0/jac

! CONSTRUCTION DE L'INVERSE TRANSPOSEE DE LA TRANSFORMATION DERIVEE
      Bk(1,1) = ( DT(2,2)*DT(3,3) - DT(2,3)*DT(3,2))*invJac
      Bk(2,1) = (-DT(1,2)*DT(3,3) + DT(1,3)*DT(3,2))*invJac
      Bk(3,1) = ( DT(1,2)*DT(2,3) - DT(1,3)*DT(2,2))*invJac

      Bk(1,2) = (-DT(2,1)*DT(3,3) + DT(3,1)*DT(2,3))*invJac
      Bk(2,2) = ( DT(1,1)*DT(3,3) - DT(3,1)*DT(1,3))*invJac
      Bk(3,2) = (-DT(1,1)*DT(2,3) + DT(2,1)*DT(1,3))*invJac

      Bk(1,3) = ( DT(2,1)*DT(3,2) - DT(3,1)*DT(2,2))*invJac
      Bk(2,3) = (-DT(1,1)*DT(3,2) + DT(3,1)*DT(1,2))*invJac
      Bk(3,3) = ( DT(1,1)*DT(2,2) - DT(2,1)*DT(1,2))*invJac

      err = OK()
      return
      end subroutine BkMat
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function jacobian(vertex, err)
      implicit none
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: vertex
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(3,3)          :: DT           = 0.0d0

! EVALUATION DU JACOBIEN
      DT(:,1) = vertex(:,2) - vertex(:,1)
      DT(:,2) = vertex(:,3) - vertex(:,1)
      DT(:,3) = vertex(:,4) - vertex(:,1)

      jacobian = DT(1,1)*(DT(2,2)*DT(3,3) - DT(3,2)*DT(2,3)) -
     &           DT(1,2)*(DT(2,1)*DT(3,3) - DT(3,1)*DT(2,3)) +
     &           DT(1,3)*(DT(2,1)*DT(3,2) - DT(3,1)*DT(2,2))

      err = OK()
      return
      end function jacobian 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine coord2CoordK(coord, nbCoord, vertex, coordK, err)
      implicit none 

! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: coord
      integer, intent(in)                             :: nbCoord
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:,:), intent(out)   :: coordK
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0

! TRANSFERE D'UNE LISTE DE COORDONNEES DE L'ELEMENT DE REFERENCE
! A L'ELEMENT COURANT
      do k = 1, nbCoord
         call El2ElK(coord(:,k), vertex, coordK(:,k), err)
      enddo

      return
      end subroutine coord2CoordK
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine coordK2Coord(coordK, nbCoord, vertex, coord, err)
      implicit none 

! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: coordK
      integer, intent(in)                             :: nbCoord
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:,:), intent(out)   :: coord
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0

! TRANSFERE D'UNE LISTE DE COORDONNEES DE L'ELEMENT COURANT
! A L'ELEMENT DE REFERENCE
      do k = 1, nbCoord
         call ElK2El(coordK(:,k), vertex, coord(:,k), err)
      enddo

      return
      end subroutine coordK2Coord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine El2ElK(xi, vertex, x, err)
      implicit none

! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: xi
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:), intent(out)     :: x
      integer, intent(out)                            :: err

! APPLICATION DE LA TRANSFORMATION DES COORDONNEES DU TETRAEDRE DE 
! REFERENCE VERS CELLES DU TETRAEDRE K (OU COURRANT)
      x = (1-xi(1)-xi(2)-xi(3))*vertex(:,1) + 
     &                    xi(1)*vertex(:,2) +
     &                    xi(2)*vertex(:,3) + 
     &                    xi(3)*vertex(:,4)

      err = OK()
      return 
      end subroutine El2ElK
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ElK2El(x, vertex, xi, err)
      implicit none

! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: x
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:), intent(out)     :: xi
      integer, intent(out)                            :: err

! VARIABLES
      double precision, dimension(3,3)                :: Bk
      double precision, dimension(3)                  :: xv
      double precision                                :: ddum

! APPLICATION DE LA TRANSFORMATION DES COORDONNEES DU TETRAEDRE COURANT
! VERS CELLES DU TETRAEDRE DE REFERENCE
      call BkMat(vertex, Bk, ddum, err)
      if(err /= OK())then
         call WriteErrMessage(err,'ElK2El')
         return
      endif

      xv(1:3) = x(1:3)-vertex(1:3,1)

      call dgemv
     &  (
     &  'T', 3, 3, 1.0d0, Bk, 3, xv, 1, 0.0d0, xi, 1
     &  )

      err = OK()
      return 
      end subroutine ElK2El
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine El2DEl3DK(xi, triaVert, x, err)
      implicit none

! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: xi
      double precision, dimension(:,:), intent(in)    :: triaVert
      double precision, dimension(:), intent(out)     :: x
      integer, intent(out)                            :: err

! APPLICATION DE LA TRANSFORMATION D'UN POINT DU TRIANGLE DE 
! REFERENCE DANS R2 VERS UN TRIANGLE QUELCONQUE DANS R3. 

      x = (1.0d0 - xi(1) - xi(2))*triaVert(:,1)
     &  + xi(1)*triaVert(:,2) 
     &  + xi(2)*triaVert(:,3)

      err = OK()
      return 
      end subroutine El2DEl3DK
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine coord2DCoord3DK(coord2D,nbCoord,triaVert,coord3DK,err)
      implicit none 

! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: coord2D
      integer, intent(in)                             :: nbCoord
      double precision, dimension(:,:), intent(in)    :: triaVert
      double precision, dimension(:,:), intent(out)   :: coord3DK
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0

! TRANSFERE D'UNE LISTE DE COORDONNEES DU TRIANGLE DE REFERENCE DANS R2 
! VERS UN TRIANGLE QUELCONQUE DANS R3. 
      do k = 1, nbCoord
         call El2DEl3DK(coord2D(:,k), triaVert, coord3DK(:,k), err)
      enddo

      return
      end subroutine coord2DCoord3DK
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine El2DEl3D(x2D, triaVert, tetraVert, x3D, err)
      implicit none

! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: x2D
      double precision, dimension(:,:), intent(in)    :: triaVert
      double precision, dimension(:,:), intent(in)    :: tetraVert
      double precision, dimension(:), intent(out)     :: x3D
      integer, intent(out)                            :: err

! VARIABLE 
      double precision, dimension(3)                  :: x3DK

! APPLICATION DE LA TRANSFORMATION D'UN POINT DU TRIANGLE DE 
! REFERENCE DANS R2 VERS UN TRIANGLE QUELCONQUE DANS R3. 
      call El2DEl3DK(x2D, triaVert, x3DK, err)

! DE L'ELEMENT COURANT A L'ELEMENT DE REFERENCE
      call ElK2El(x3DK, tetraVert, x3D, err)

      err = OK()
      return 
      end subroutine El2DEl3D
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine coord2DCoord3D
     &  (
     &  coord2D, nbCoord, triaVert, tetraVert, coord3D, err
     &  )
      implicit none 

! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: coord2D
      integer, intent(in)                             :: nbCoord
      double precision, dimension(:,:), intent(in)    :: triaVert
      double precision, dimension(:,:), intent(in)    :: tetraVert
      double precision, dimension(:,:), intent(out)   :: coord3D
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0

! TRANSFERE D'UNE LISTE DE COORDONNEES DE L'ELEMENT COURANT
! A L'ELEMENT DE REFERENCE
      do k = 1, nbCoord
         call El2DEl3D
     &   (
     &   coord2D(:,k), triaVert, tetraVert, coord3D(:,k), err
     &   )
      enddo

      return
      end subroutine coord2DCoord3D
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function AreaJacobian(triaVert,normal)
      implicit none
! ARGUMENTS
      double precision, dimension(3,3), intent(in) ::triaVert
      double precision, dimension(3), optional     :: normal

! VARIABLES
      double precision, dimension(3)               :: u
      double precision, dimension(3)               :: v
      double precision, dimension(3)               :: uXv

! EVALUATION DE L'ELEMENT D'AIRE
      u = triaVert(:,2) - triaVert(:,1)
      v = triaVert(:,3) - triaVert(:,1)

      uXv = CrossProduct(u,v)
      
      if(present(normal))then
         normal = uXv/sqrt(uXv(1)**2.0d0+uXv(2)**2.0d0+uXv(3)**2.0d0)
      endif

      AreaJacobian = uXv(1)*uXv(1) + uXv(2)*uXv(2) + uXv(3)*uXv(3)
      
      AreaJacobian = DSQRT(AreaJacobian)
      end function AreaJacobian
!======================================================================!
!                                                                      !
!======================================================================!
      function CrossProduct(u,v)
      implicit none 
! SORTIE
      double precision, dimension(3)            :: CrossProduct

! ARGUMENTS
      double precision, dimension(3), intent(in):: u
      double precision, dimension(3), intent(in):: v

! CALCUL DU PRODUIT VECTORIEL
      CrossProduct(1) = u(2)*v(3) - u(3)*v(2)
      CrossProduct(2) = u(3)*v(1) - u(1)*v(3)
      CrossProduct(3) = u(1)*v(2) - u(2)*v(1)

      return
      end function CrossProduct    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirectionNormal(normal,NodRef,NodExclu)
      implicit none 

! ARGUMENTS
      double precision, dimension(:), intent(inout)   :: normal
      double precision, dimension(:), intent(in)      :: NodRef
      double precision, dimension(:), intent(in)      :: NodExclu
! VARIABLES
      double precision, dimension(3)                  :: vect
      double precision                                :: dist1
      double precision                                :: dist2


! CALCUL DE LA DISTANCE 1
      vect = normal+NodRef
      dist1 = sqrt((vect(1)-NodExclu(1))**2+(vect(2)-NodExclu(2))**2+
     &            (vect(3)-NodExclu(3))**2)
      vect = NodRef-normal
      dist2 = sqrt((vect(1)-NodExclu(1))**2+(vect(2)-NodExclu(2))**2+
     &            (vect(3)-NodExclu(3))**2)
      if(dist1<dist2)then
         normal = -normal
      endif


      return
      end subroutine DirectionNormal  
!======================================================================!
!                                                                      !
!======================================================================!
      end module TransformMod
