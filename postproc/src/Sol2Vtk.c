#include "Solution.h"

int main(int argc, char **argv)
{
   int            i;
   int            err;
   sol            solution;
   char           filename[72];
   char           CoordFile[72];
   char           ConnectFile[72];
   char           VariableFile[72];
   char          *cptr;
   FILE          *fptr;
/* Verification */
   if(argc <= 1) 
   {
      printf("Il manque au moins un fichier en entree!\n");
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");
      return 1;
   }
   
/* Fichier a convertir */   
   cptr = strrchr(argv[1],'.');
   if(cptr == NULL || strcmp(cptr+1,"sol") != 0)
   {
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");
      return 1;
   }    
   
/* Aquisition du "basename" des fichiers */
   strcpy(filename, argv[1]);
   cptr = strrchr(filename,'_');
   if(cptr == NULL)
   {
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");
      return 1;
   }
   *cptr = '\0';

/* Construction des noms de fichiers */
   strcpy(CoordFile,filename);
   strcat(CoordFile,".crd");
   
   strcpy(ConnectFile,filename);
   strcat(ConnectFile,".cnct");
   
   strcpy(VariableFile,filename);   
   strcat(VariableFile,".var");
   
/* Verification */
/* Premier fichier */
   fptr = fopen(CoordFile,"r");
   if(fptr == NULL)
   {
      printf("Fichier %s inexistant!\n",CoordFile);
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent \respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");      
      return 1;
   }
   fclose(fptr);

/* Second fichier */   
   fptr = fopen(ConnectFile,"r");
   if(fptr == NULL)
   {
      printf("Fichier %s inexistant!\n",ConnectFile);
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");      
      return 1;
   }
   fclose(fptr);
   
/* Troisieme fichier */   
   fptr = fopen(VariableFile,"r");
   if(fptr == NULL)
   {
      printf("Fichier %s inexistant!\n",VariableFile);
      printf("Appel    : sol2vtk <fichier/liste de fichier>.sol.\n");
      printf("Regle    : Les fichiers de *.crd, *.cnct et *.var doivent respecter la regle suivante : \n");
      printf("           iter.(crn/cnct/var) et iter_(no de fichier).sol.\n");
      printf("Remarque : iter peut etre remplace par un autre nom, mais doit etre le meme pour toute les extensions.\n");      
      return 1;
   }
   fclose(fptr);


/* Debut de la convesion */ 
   err = NewSolution(&solution, CoordFile, ConnectFile, VariableFile, argv[1]);
   if(err != EXIT_SUCCESS)
   {
#if VERBOSE == 1
      printf("La conversion a echouee!\n");
#endif
      return EXIT_FAILURE;
   }
 
/* Le premier fichier */   
/* Extraction du nom de fichier sans extension */ 
   strcpy(filename,argv[1]);
   cptr = strrchr(filename,'.');
   *cptr = '\0';   

/* Ecriture du fichier */
#if VERBOSE == 1
   printf("%s.sol => %s.vtk\n",filename,filename);
#endif
   err = WriteVTK(&solution, filename);
   if(err != EXIT_SUCCESS)
   {
#if VERBOSE == 1
      printf("La conversion a echouee!\n");
#endif
      return EXIT_FAILURE;
   }
      
/* Les autres */   
   for(i = 2; i < argc; i++)
   {     
      cptr = strrchr(argv[i],'.');
      if(cptr != NULL && strcmp(cptr+1,"sol") == 0)
      {    
/* Extraction du nom de fichier sans extension */       
         strcpy(filename,argv[i]);
         cptr = strrchr(filename,'.');
         *cptr = '\0'; 
      
/* Mise a jour du fichier *.sol */
         err = UpdateSolution(&solution, argv[i]);
         if(err != EXIT_SUCCESS)
         {
#if VERBOSE == 1
            printf("La conversion a echouee!\n");
#endif
            return EXIT_FAILURE;
         }
/* Ecriture du fichier */
#if VERBOSE == 1
         printf("%s.sol => %s.vtk\n",filename,filename);
#endif
         err = WriteVTK(&solution, filename);
         if(err != EXIT_SUCCESS)
         {
#if VERBOSE == 1
            printf("La conversion a echouee!\n");
#endif
            return EXIT_FAILURE;
         }
      }
   }
   
/* Desallocation */   
   err = FreeSolution(&solution);
   if(err != EXIT_SUCCESS)
   {
#if VERBOSE == 1
      printf("La conversion a echouee!\n");
#endif
      return EXIT_FAILURE;
   }
   
   return EXIT_SUCCESS;
}
