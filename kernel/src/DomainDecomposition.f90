      module DomainDecompositionMod
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use BlasAddonsMod
      use ServiceFunctionMod
      implicit none 
      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!      
      private                       :: DDAllocAndReadCoord
      private                       :: DDAllocAndReadTetra
      private                       :: DDAllocAndReadTria
      private                       :: DDTetraAnalyse
      private                       :: DDTetraRenum
      private                       :: DDgetNbCoordFromFile
      contains
  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DomainDecomp
     &  (
     &  nparts, epart, eperm, nbElement, connect, npart,  
     &  nbCoord, coord, nbElVert, err
     &  )
      implicit none  
! ARGUMENT(S)
      integer, intent(in)                                   :: nparts
      integer, dimension(:), pointer, intent(inout)         :: epart
      integer, dimension(:), pointer, intent(inout)         :: eperm
      integer, intent(out)                                  :: nbElement
      integer, dimension(:), pointer, intent(inout)         :: connect
      integer, dimension(:), pointer, intent(inout)         :: npart
      integer, intent(out)                                  :: nbCoord
      double precision, dimension(:), pointer, intent(inout):: coord
      integer, intent(in)                                   :: nbElVert
      integer, intent(out)                                  :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i            = 0 
      integer                                   :: J            = 0 
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: idum
      integer                                   :: itmp
      integer                                   :: imax
      integer                                   :: rank = 0
      logical                                   :: isrenum
      integer, dimension(:), pointer            :: renum        =>NULL()
      integer, dimension(:), pointer            :: pdum         =>NULL()
      
      double precision                          :: ti,tf

      call cpu_time(time=ti)
! CHARGEMENT DES TETRA ET DE LEUR TAG
      call DDAllocAndReadTetra
     &     (
     &     nbTetra,Tetra,TetraTag,err
     &     )

      
! ANALYSE ET RENUMEROTATION DES TETRA SI NECESSAIRE
      call DDTetraAnalyse(nbTetra,Tetra,isRenum,renum,nbCoord,err)
      if(isrenum) call DDTetraRenum(nbTetra,Tetra,renum,err)
      
! CHARGEMENT DES COORDONEES SELON LA RENUMEROTATION
      call DDAllocAndReadCoord(nbCoord, Coord, renum, err)
      
! CHARGEMENT DES TRIANGLES ET DE LEUR TAG
      call DDAllocAndReadTria(nbTria,Tria,TriaTag,renum,err)
      
! PARTITIONNEMENT DU MAILLAGE AVEC METIS
      allocate(epart(nbTetra))
      if(err==0) allocate(npart(nbCoord), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DomainDecomp')
         return 
      endif
      
      call METIS_PartMeshNodal
     &  (
     &  nbTetra, nbCoord, Tetra, 2, 1, nparts, idum, epart, npart
     &  )         

! TRI DU PARTITIONNEMENT SELON LES PROCESSUS
      allocate(eperm(nbTetra), stat=err)
      if(err==0) allocate(pdum(nparts+1), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DomainDecomp')
         return 
      endif
      
! CORRECTION DU PARTITIONNEMENT
      do i = 1, nbTetra
         FINDEX = (i-1)*4 + 1
         LINDEX =     i*4
         
         imax = 0
         do j = FINDEX, LINDEX
            idum = Tetra(j)
            if(npart(idum) > imax) imax = npart(idum)
         enddo  
         epart(i) = imax
      enddo    

      call IZEROS(nbCoord, npart)
      do i = 1, nbTetra
         FINDEX = (i-1)*4 + 1
         LINDEX =     i*4
         
         do j = FINDEX, LINDEX
            idum = Tetra(j)
            if(npart(idum) < epart(i))  npart(idum) = epart(i)
         enddo  
      enddo  

! INITIALISATION DE EPERM A L'IDENTITE
      do i = 1, nbTetra
         eperm(i) = i
      enddo      
      call iqsort2(epart, eperm, 1, nbTetra)
      
! STOCKAGE CREUX
      pdum     = 0 
      pdum(1)  = 1
      do i = 1, nparts
         idum = pdum(i)
         idum = idum + 1
         
         do while(epart(idum) == i .and. idum < nbTetra) 
            idum = idum + 1
         enddo
         pdum(i+1) = idum
      enddo
      pdum(nparts + 1) = nbTetra + 1
      
      do i = 1, nparts
         call iqsort(eperm, pdum(i), pdum(i+1)-1)
      enddo
      
!       do i = 1, nbTetra
!          write(911,*) Tetra((eperm(i)-1)*4+1:eperm(i)*4), epart(i)
!       enddo  

! MODIFICATION DE EPART
      deallocate(epart)
      epart => pdum 
      nullify(pdum)

! DESALLOCATION 
      deallocate(renum)
      nullify(renum)
      
      call cpu_time(time=tf)
      if(IOS_STATISTICS)
     &   call runtime("Decomposition de domaine", ti, tf)
      
      err = OK()
      return
      
      end subroutine DomainDecomp
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine DomainDecomp
!      &  (
!      &  nparts, epart, eperm, nbTetra, Tetra, TetraTag, npart, nbCoord, 
!      &  coord, nbTria, Tria, TriaTag, err
!      &  )
!       implicit none  
! ! ARGUMENT(S)
!       integer, intent(in)                                   :: nparts
!       integer, dimension(:), pointer, intent(inout)         :: epart
!       integer, dimension(:), pointer, intent(inout)         :: eperm
!       integer, intent(out)                                  :: nbTetra
!       integer, dimension(:), pointer, intent(inout)         :: Tetra
!       integer, dimension(:), pointer, intent(inout)         :: TetraTag
!       integer, dimension(:), pointer, intent(inout)         :: npart
!       integer, intent(out)                                  :: nbCoord
!       double precision, dimension(:), pointer, intent(inout):: coord
!       integer, intent(out)                                  :: nbTria
!       integer, dimension(:), pointer, intent(inout)         :: Tria
!       integer, dimension(:), pointer, intent(inout)         :: TriaTag
!       integer, intent(out)                                  :: err

! ! VARIABLE(S)
!       character(CST_BUFFLEN)                    :: buffer       = ''
!       integer                                   :: i            = 0 
!       integer                                   :: J            = 0 
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: idum
!       integer                                   :: itmp
!       integer                                   :: imax
!       integer                                   :: rank = 0
!       logical                                   :: isrenum
!       integer, dimension(:), pointer            :: renum        =>NULL()
!       integer, dimension(:), pointer            :: pdum         =>NULL()
      
!       double precision                          :: ti,tf

!       call cpu_time(time=ti)
! ! CHARGEMENT DES TETRA ET DE LEUR TAG
!       call DDAllocAndReadTetra(nbTetra,Tetra,TetraTag,err)

      
! ! ANALYSE ET RENUMEROTATION DES TETRA SI NECESSAIRE
!       call DDTetraAnalyse(nbTetra,Tetra,isRenum,renum,nbCoord,err)
!       if(isrenum) call DDTetraRenum(nbTetra,Tetra,renum,err)
      
! ! CHARGEMENT DES COORDONEES SELON LA RENUMEROTATION
!       call DDAllocAndReadCoord(nbCoord, Coord, renum, err)
      
! ! CHARGEMENT DES TRIANGLES ET DE LEUR TAG
!       call DDAllocAndReadTria(nbTria,Tria,TriaTag,renum,err)
      
! ! PARTITIONNEMENT DU MAILLAGE AVEC METIS
!       allocate(epart(nbTetra))
!       if(err==0) allocate(npart(nbCoord), stat=err)
!       if(err /= 0) then 
!          err = MEMORY_ERR()
!          call WriteErrMessage(err, 'DomainDecomp')
!          return 
!       endif
      
!       call METIS_PartMeshNodal
!      &  (
!      &  nbTetra, nbCoord, Tetra, 2, 1, nparts, idum, epart, npart
!      &  )         

! ! TRI DU PARTITIONNEMENT SELON LES PROCESSUS
!       allocate(eperm(nbTetra), stat=err)
!       if(err==0) allocate(pdum(nparts+1), stat=err)
!       if(err /= 0) then 
!          err = MEMORY_ERR()
!          call WriteErrMessage(err, 'DomainDecomp')
!          return 
!       endif
      
! ! CORRECTION DU PARTITIONNEMENT
!       do i = 1, nbTetra
!          FINDEX = (i-1)*4 + 1
!          LINDEX =     i*4
         
!          imax = 0
!          do j = FINDEX, LINDEX
!             idum = Tetra(j)
!             if(npart(idum) > imax) imax = npart(idum)
!          enddo  
!          epart(i) = imax
!       enddo    

!       call IZEROS(nbCoord, npart)
!       do i = 1, nbTetra
!          FINDEX = (i-1)*4 + 1
!          LINDEX =     i*4
         
!          do j = FINDEX, LINDEX
!             idum = Tetra(j)
!             if(npart(idum) < epart(i))  npart(idum) = epart(i)
!          enddo  
!       enddo  

! ! INITIALISATION DE EPERM A L'IDENTITE
!       do i = 1, nbTetra
!          eperm(i) = i
!       enddo      
!       call iqsort2(epart, eperm, 1, nbTetra)
      
! ! STOCKAGE CREUX
!       pdum     = 0 
!       pdum(1)  = 1
!       do i = 1, nparts
!          idum = pdum(i)
!          idum = idum + 1
         
!          do while(epart(idum) == i .and. idum < nbTetra) 
!             idum = idum + 1
!          enddo
!          pdum(i+1) = idum
!       enddo
!       pdum(nparts + 1) = nbTetra + 1
      
!       do i = 1, nparts
!          call iqsort(eperm, pdum(i), pdum(i+1)-1)
!       enddo
      
! !       do i = 1, nbTetra
! !          write(911,*) Tetra((eperm(i)-1)*4+1:eperm(i)*4), epart(i)
! !       enddo  

! ! MODIFICATION DE EPART
!       deallocate(epart)
!       epart => pdum 
!       nullify(pdum)

! ! DESALLOCATION 
!       deallocate(renum)
!       nullify(renum)
      
!       call cpu_time(time=tf)
!       if(IOS_STATISTICS)
!      &   call runtime("Decomposition de domaine", ti, tf)
      
!       err = OK()
!       return
      
!       end subroutine DomainDecomp
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDAllocAndReadTetra(nbTetra,Tetra,TetraTag,err)
      implicit none 
! ARGUMENTS
      integer, intent(out)                         :: nbTetra
      integer, dimension(:), pointer, intent(out)  :: Tetra
      integer, dimension(:), pointer, intent(out)  :: TetraTag
      integer, intent(out)                         :: err 
      
! VARIABLES
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i   
      integer                                   :: FINDEX
      integer                                   :: LINDEX
      
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer    
      
      do while(trim(buffer) /= 'Tetrahedra')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'DDAllocAndReadTetra')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Tetrahedra') then
         read(IOS_MESH,*) nbTetra
      endif

! ALLOCATION DE LA TABLE CONNECT
      allocate(Tetra(4*nbTetra), stat = err)
      if(err == 0) allocate(TetraTag(nbTetra), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DDAllocAndReadTetra')
         return 
      endif

! ACQUISITION DE LA CONECTIVITE DES Element
      do i=1, nbTetra
         FINDEX = (i-1)*4 + 1
         LINDEX =     i*4
         read(IOS_MESH,*) Tetra(FINDEX:LINDEX), TetraTag(i)
      enddo     
      close(IOS_MESH)
      
      return 
      end subroutine DDAllocAndReadTetra    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDTetraAnalyse(nbTetra,Tetra,isRenum,renum,nbCoord,err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: nbTetra
      integer, dimension(:), pointer, intent(in)   :: Tetra
      logical, intent(out)                         :: isRenum
      integer, dimension(:), pointer, intent(out)  :: renum
      integer, intent(out)                         :: nbCoord
      integer, intent(out)                         :: err

! VARIABLE()
      integer                                   :: i            = 0
      integer                                   :: newNum       = 0

! ACQUISITION DU NOMBRE DE NOEUDS GEOMETRIQUES
      nbCoord = DDgetNbCoordFromFile(err)
      if(err /= 0) return

! ALLOCATION
      allocate(renum(nbCoord), stat = err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'TetraAnalyse')
      endif 

      call IZEROS(nbCoord, renum)
! ANALYSE
! VERIFICATION DES NOEUDS UTILISES
      do i = 1, 4*nbTetra
         renum(Tetra(i)) = 1
      enddo 

! VERIFICATION DE LA NUMEROTATION 
      newNum = 0
      do i =1, nbCoord
         if(renum(i) /= 0)then
            newNum   = newNum + 1
            renum(i) = newNum
         else
            isRenum = .true.
         endif
      enddo

! ATTRIBUTION DU NOMBRE DE NOEUD GEOMETRIQUE
      if(isRenum)then
         nbCoord = newNum
      endif

      err = OK()
      return
      end subroutine DDTetraAnalyse
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDTetraRenum(nbTetra,Tetra,renum,err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                          :: nbTetra
      integer, dimension(:), intent(inout)         :: Tetra
      integer, dimension(:), intent(in)            :: renum
      integer, intent(out)                         :: err

! VARIABLE()
      integer                                   :: i            = 0

! RENUMEROTATION DE LA CONNECTIVITE
      do i = 1, 4*nbTetra
         Tetra(i) = renum(Tetra(i))
      enddo

      err = OK()
      return
      end subroutine DDTetraRenum
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDAllocAndReadTria(nbTria,Tria,TriaTag,renum,err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                         :: nbTria
      integer, dimension(:), pointer, intent(out)  :: Tria
      integer, dimension(:), pointer, intent(out)  :: TriaTag
      integer, dimension(:), intent(in)            :: renum
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer, dimension(3)                     :: vert         = 0
      character(CST_BUFFLEN)                    :: buffer       = '' 

! RECHERCHE ET ACQUISITION DU NOBBRE D'Element DE SURFACE (INTERFACE)
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Triangles')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'DDAllocAndReadTria')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Triangles') then
         read(IOS_MESH,*) nbTria
      endif

      allocate(Tria(3*nbTria), stat=err)
      if(err==0) allocate(TriaTag(nbTria), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DDAllocAndReadTria')
      endif

! CONSTRUCTION DES LA LISTE ELEMENT DE SURFACE ELEMENT TAG
      do i = 1 , nbTria
         read(IOS_MESH,*) vert, TriaTag(i)

         Tria((i-1)*3 + 1) = renum(vert(1))
         Tria((i-1)*3 + 2) = renum(vert(2))
         Tria((i-1)*3 + 3) = renum(vert(3))
      enddo
      
      close(IOS_MESH)
      err = OK()
      end subroutine  DDAllocAndReadTria      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDAllocAndReadCoord(nbCoord, Coord, renum, err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                                   :: nbCoord
      double precision, dimension(:), pointer, intent(out)  :: Coord
      integer, dimension(:), intent(in)                     :: renum
      integer, intent(out)                                  :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

      integer                                   :: i            = 0
      integer                                   :: idum 
      integer                                   :: FINDEX
      integer                                   :: LINDEX
      double precision, dimension(3)            :: dcoord       = 0.0d0

! ATTENTION, IL FAUT CHARGER ET CORRIGER LA CONNECTIVITE
! AINSI QU'EFFECTUER LA CONSTRUCTION DES GRAPHES AVANT.
! ALLOCATION DE LA TABLE COORD     
      allocate(coord(3*nbCoord), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DDAllocAndReadCoord')
         return
      endif

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'DDAllocAndReadCoord')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) idum
      endif

! ACQUISIITON DE LA LISTE DES NOUEDS GEOMETRIQUES
      do i=1, idum
         read(IOS_MESH,*) dcoord(:)
         if(renum(i) /= 0)then
            FINDEX = (renum(i)-1)*3 + 1
            LINDEX =     renum(i)*3
            
            coord(FINDEX:LINDEX) = dcoord(:)
         endif
      enddo
      close(IOS_MESH)

      err = OK()
      return
      end subroutine DDAllocAndReadCoord      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function DDgetNbCoordFromFile(err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            DDgetNbCoordFromFile = 0
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'DDgetNbCoordFromFile')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) DDgetNbCoordFromFile
      endif
      close(IOS_MESH)

      return
      end function DDgetNbCoordFromFile
!======================================================================!
!                                                                      !
!======================================================================!
      end module DomainDecompositionMod