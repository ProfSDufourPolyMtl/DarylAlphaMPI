      program Daryl
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use MPI
      use ErrorMod
      use IOStreamMod 
      use NonLinSolverMod
      implicit none 

! VARIABLE(S)
      type(NLSData)                                      :: NLS
      integer                                            :: err 
      integer                                            :: rank
      double precision                                   :: ddum
      double precision                                   :: ti, tf

! DEMARRAGE DE MPI 
      call MPI_INIT(err)
      if(err /= 0)then 
         err = FAILURE()
         err = FAILURE()
         write(IOS_STDOUT,'(a)') 'Echec de l''initialisation de MPI.'
         stop
      endif
      
! ACQUISITION DU RANG DU PROCESSUS
      call MPI_COMM_RANK(MPI_COMM_WORLD, rank, err)
      
! HERE WE GO!
      if(rank == 0)then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,*)
         
         call SplashScreen()
      endif
      call MPI_BARRIER(MPI_COMM_WORLD, err)
            
! INITIALISATION     
      call NLSInitialize(NLS, err)
      call MPI_BARRIER(MPI_COMM_WORLD, err)

! LANCEMENT DE LA SIMULATION (APOCALYPSE NOW!!!!!)
      call cpu_time(time=ddum)
      call MPI_ALLREDUCE
     &   (
     &   ddum, ti, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD, err
     &   )

      call NLSSolve(NLS, err)
      if(err /= 0) stop
      
      call MPI_BARRIER(MPI_COMM_WORLD, err)

      call cpu_time(time=ddum)
      call MPI_ALLREDUCE
     &   (
     &   ddum, tf, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, err
     &   )
     
      if(rank == 0)then 
         call runtime('', ti, tf)

         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'DESTRUCTION DU SOLVEUR'
      endif 
         
      call NLSFinalize(NLS, err) 
      if(err /= 0) stop

      if(rank == 0)then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'CIAO!'
      endif 
      
      call MPI_FINALIZE(err)
      end program Daryl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SplashScreen()
      use IOStreamMod
      implicit none
      write(IOS_STDOUT,'(a)')
     &   '       _____                                                 '
      write(IOS_STDOUT,'(a)')
     &   '      |  __ \       ___       _____   __    __  _            '
      write(IOS_STDOUT,'(a)')
     &   '      | |  \ |     / _ \     |  _  \  \ \  / / | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |  | |    / /_\ \    | |_| |   \ \/ /  | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |  | |   / _____ \   | __  /    \  /   | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |__/ |  / /     \ \  | | \ \    / /    | |____       '
      write(IOS_STDOUT,'(a)')
     &   '      |_____/  /_/       \_\ |_|  \_\  /_/     |______|      '
      write(IOS_STDOUT,'(a)')
     &   " ___________________________________________________________ "
      write(IOS_STDOUT,'(a)')
     &   "|                                                           |"
      write(IOS_STDOUT,'(a)')
     &   "| Version : SIGLOVE OR HOW I STOP WARNING AND LOVE SIGSEGVS |"
      write(IOS_STDOUT,'(a)')
     &   "| Auteurs : Roland Rivard, Yann-Meing Law-Kam Cio et        |"
      write(IOS_STDOUT,'(a)')
     &   "|           Daniel Levesque                                 |"
      write(IOS_STDOUT,'(a)')
     &   "| 2008-2014                                                 |"
      write(IOS_STDOUT,'(a)')
     &   "|___________________________________________________________|"
      write(IOS_STDOUT,'(a)')
     &   "                                                             "
      write(IOS_STDOUT,'(a)')
     &   "*************************************************************"
      write(IOS_STDOUT,'(a)')
     &   "*                   HAVE A LOT OF FUN!                      *"
      write(IOS_STDOUT,'(a)')
     &   "*************************************************************"
      return
      end subroutine SplashScreen      
!======================================================================!
!                                                                      !
!======================================================================!      
