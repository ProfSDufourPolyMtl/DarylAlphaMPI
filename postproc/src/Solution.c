#include "Solution.h"

// #define VALIDATION

/*====================================================================*/
/* Pour la gestion des element de Nedelec                             */
/*====================================================================*/

double const Nedelec1[4][6] = {{1.0,  0.0, 0.0, 0.0,  0.0, 0.0},
                               {1.0,  0.0, 0.0, 0.0,  0.0, 0.0},
                               {0.0, -1.0, 1.0, 0.0,  0.0, 0.0},
                               {0.0,  0.0, 0.0, 1.0, -1.0, 0.0}};

double const Nedelec2[4][6] = {{0.0, 0.0, 1.0, 0.0, 0.0,  0.0},
                               {1.0, 1.0, 0.0, 0.0, 0.0,  0.0},
                               {0.0, 0.0, 1.0, 0.0, 0.0,  0.0},
                               {0.0, 0.0, 0.0, 1.0, 0.0, -1.0}};

double const Nedelec3[4][6] = {{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                               {1.0, 0.0, 0.0, 0.0, 1.0, 0.0},
                               {0.0, 0.0, 1.0, 0.0, 0.0, 1.0},
                               {0.0, 0.0, 0.0, 1.0, 0.0, 0.0}};
                               
int const edge[6][2] = {{0,1},{1,2},{0,2},{0,3},{1,3},{2,3}};
                               
void transform(double *V1, double *V2, double *V3, double *V4, double Bk[3][3])
{
/* Variables */
   double DT[3][3];
   double jac;
   double invJac;
   
/* CALCUL DE LA MATRICE DE CHANGEMENT DE BASE */
/* COEFFICIENTS DE LA DERIVEE  DE LA TRANSFORMATION */
      DT[0][0] = V2[0] - V1[0];
      DT[1][0] = V2[1] - V1[1];
      DT[2][0] = V2[2] - V1[2];
      
      DT[0][1] = V3[0] - V1[0];
      DT[1][1] = V3[1] - V1[1];
      DT[2][1] = V3[2] - V1[2];
      
      DT[0][2] = V4[0] - V1[0];     
      DT[1][2] = V4[1] - V1[1];      
      DT[2][2] = V4[2] - V1[2];

/* CALCUL DU JACOBIEN */
      jac    = DT[0][0]*(DT[1][1]*DT[2][2] - DT[2][1]*DT[1][2]) -
               DT[0][1]*(DT[1][0]*DT[2][2] - DT[2][0]*DT[1][2]) +
               DT[0][2]*(DT[1][0]*DT[2][1] - DT[2][0]*DT[1][1]);

      invJac = 1.0/jac;

/* CONSTRUCTION DE L'INVERSE TRANSPOSEE DE LA TRANSFORMATION DERIVEE */
      Bk[0][0] = ( DT[1][1]*DT[2][2] - DT[1][2]*DT[2][1])*invJac;
      Bk[1][0] = (-DT[0][1]*DT[2][2] + DT[0][2]*DT[2][1])*invJac;
      Bk[2][0] = ( DT[0][1]*DT[1][2] - DT[0][2]*DT[1][1])*invJac;

      Bk[0][1] = (-DT[1][0]*DT[2][2] + DT[2][0]*DT[1][2])*invJac;
      Bk[1][1] = ( DT[0][0]*DT[2][2] - DT[2][0]*DT[0][2])*invJac;
      Bk[2][1] = (-DT[0][0]*DT[1][2] + DT[1][0]*DT[0][2])*invJac;

      Bk[0][2] = ( DT[1][0]*DT[2][1] - DT[2][0]*DT[1][1])*invJac;
      Bk[1][2] = (-DT[0][0]*DT[2][1] + DT[2][0]*DT[0][1])*invJac;
      Bk[2][2] = ( DT[0][0]*DT[1][1] - DT[1][0]*DT[0][1])*invJac;
}


/*====================================================================*/
/* Prototypes des fonction de service                                  */
/*====================================================================*/
int NewVariable(var *Variable, FILE *fin);
int FreeVariable(var *Variable);

int ReadVariableFile(sol *solution, char const *VariableFile);
int ReadCoordFile(sol *solution, char const *CoordFile);
int ReadConnectFile(sol *solution, char const *ConnectFile);
int ReadSolutionFile(sol *solution, char const *SolutionFile);

int SetUpWriter(sol *solution);
/*====================================================================*/
/*                                                                    */
/*====================================================================*/

                  /* Implementation des "methodes" */

/*====================================================================*/
/* Structure de donnee sol                                            */
/*====================================================================*/
int NewSolution(sol *solution, char const *CoordFile, char const *ConnectFile, 
                char const *VariableFile, char const *SolutionFile)
{
/* Variables */   
   int            err;
   
/* Initialisation */
   solution->ElType[0]    = '\0';
   solution->ElNbNode     = 0;
   solution->ElNbVertNode = 0;
   solution->ElNbEdgeNode = 0;
   solution->ElNbFaceNode = 0;
   solution->ElNbIntNode  = 0;
   solution->ElNbVect     = 0;
   solution->ElNbEdgeVect = 0;
   solution->ElNbFaceVect = 0;
   solution->ElNbDNode    = 0;
   solution->ElNbVertDNode= 0;
   solution->ElNbEdgeDNode= 0;
   solution->ElNbFaceDNode= 0;
   solution->ElNbIntDNode = 0;
   solution->ElNbDVect    = 0;
   solution->ElNbEdgeDVect= 0;

   solution->NbNode       = 0;
   solution->NbGeoNode    = 0;
   solution->NbEdgeNode   = 0;
   solution->NbFaceNode   = 0;
   solution->NbIntNode    = 0;  
   solution->NbGeoDNode   = 0;
   solution->NbEdgeDNode  = 0;
   solution->NbFaceDNode  = 0;
   solution->NbIntDNode   = 0; 
   solution->Coord        = NULL;
   
   solution->NbElement    = 0;
   solution->NbElNode     = 0;
   solution->Connect      = NULL;
   
   solution->NbVariable   = 0;
   solution->Variable     = NULL;
     
   solution->iterNb       = 0;  
   solution->NbDof        = 0;
   solution->NbOptDof     = 0;
   solution->Data         = NULL;

/* Allocation et chargement de la solution */
   err = ReadVariableFile(solution, VariableFile);
   if(err != EXIT_SUCCESS) return EXIT_FAILURE;
   
   err = ReadCoordFile(solution, CoordFile);
   if(err != EXIT_SUCCESS) return EXIT_FAILURE;
   
   err = ReadConnectFile(solution, ConnectFile);
   if(err != EXIT_SUCCESS) return EXIT_FAILURE;
   
   err = ReadSolutionFile(solution, SolutionFile);  
   if(err != EXIT_SUCCESS) return EXIT_FAILURE;
   
/* Tableaux de travail */
   solution->NbVal = (int *) calloc(solution->NbNode,sizeof(int));
   if(solution->NbVal == NULL) return EXIT_FAILURE;
   
   solution->Val    = (double *) calloc(solution->NbNode,sizeof(double));
   if(solution->Val == NULL) return EXIT_FAILURE;
   
   solution->NbCntVar = 0;
   solution->CntVar   = (int *) calloc(solution->NbVariable,sizeof(int));
   if(solution->CntVar == NULL) return EXIT_FAILURE;
   
   solution->NbEdgVar = 0;
   solution->EdgVar   = (int *) calloc(solution->NbVariable,sizeof(int));
   if(solution->EdgVar == NULL) return EXIT_FAILURE;
   
   solution->NbCstVar = 0;
   solution->CstVar   = (int *) calloc(solution->NbVariable,sizeof(int));
   if(solution->CstVar == NULL) return EXIT_FAILURE;
   
   solution->NbDiscVar = 0;
   solution->DiscVar   = (int *) calloc(solution->NbVariable,sizeof(int));
   if(solution->DiscVar == NULL) return EXIT_FAILURE;
   
   solution->V1   = (double *) calloc(solution->NbNode,sizeof(double));
   if(solution->V1 == NULL) return EXIT_FAILURE;
   
   solution->V2   = (double *) calloc(solution->NbNode,sizeof(double));
   if(solution->V2 == NULL) return EXIT_FAILURE;
   
   solution->V3   = (double *) calloc(solution->NbNode,sizeof(double));
   if(solution->V3 == NULL) return EXIT_FAILURE;

   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int FreeSolution(sol *solution)
{
/* Variables */
   int            i;
   int            err;
   
/* Remise a zero */
   solution->ElType[0]    = '\0';
   solution->ElNbNode     = 0;
   solution->ElNbVertNode = 0;
   solution->ElNbEdgeNode = 0;
   solution->ElNbFaceNode = 0;
   solution->ElNbIntNode  = 0;
   solution->ElNbVect     = 0;
   solution->ElNbEdgeVect = 0;
   solution->ElNbFaceVect = 0;
   solution->ElNbDNode    = 0;
   solution->ElNbVertDNode= 0;
   solution->ElNbEdgeDNode= 0;
   solution->ElNbFaceDNode= 0;
   solution->ElNbIntDNode = 0;
   solution->ElNbDVect    = 0;
   solution->ElNbEdgeDVect= 0;

/* Desallocation de la table des coordonnees */   
   for(i = 0; i < solution->NbNode; i++)
   {
      free(solution->Coord[i]);
      solution->Coord[i] = NULL;
   }
   free(solution->Coord);
   free(solution->Renum);
   
   solution->NbNode     = 0;
   solution->NbGeoNode  = 0;
   solution->NbEdgeNode = 0;
   solution->NbFaceNode = 0;
   solution->NbIntNode  = 0; 
   solution->NbGeoDNode = 0;
   solution->NbEdgeDNode= 0;
   solution->NbFaceDNode= 0;
   solution->NbIntDNode = 0;  
   solution->Coord      = NULL;
   
/* Desallocation de la table de connectivite */  
   for(i = 0; i < solution->NbElement; i++)
   {
      free(solution->Connect[i]);
      solution->Connect[i] = NULL;
   }
   free(solution->Connect);
   
   solution->NbElement = 0;
   solution->NbElNode  = 0;
   solution->Connect   = NULL;
   
/* Desallocation de la table des variables */ 
   for(i = 0; i < solution->NbVariable; i++)
   {
      err = FreeVariable(&solution->Variable[i]);
   }
   free(solution->Variable);
   
   solution->NbVariable = 0;
   solution->Variable   = NULL;
     
   solution->iterNb     = 0;
   
/* Desallocation des donnees de la solution */   
   free(solution->Data);
   solution->NbDof    = 0;
   solution->NbOptDof = 0;
   solution->Data     = NULL;
   
/* Desallocarion des tableau de travail */
   free(solution->NbVal);
   solution->NbVal = NULL;
   
   free(solution->Val);
   solution->Val = NULL;
   
   free(solution->CntVar);
   solution->CntVar = NULL;  
   solution->NbCntVar = 0;
   
   free(solution->EdgVar);
   solution->EdgVar = NULL;  
   solution->NbEdgVar = 0;
   
   free(solution->CstVar);
   solution->CstVar = NULL;  
   solution->NbCstVar = 0;

   free(solution->DiscVar);
   solution->DiscVar = NULL;  
   solution->NbDiscVar = 0;
   
   free(solution->V1);
   solution->V1 = NULL;
   
   free(solution->V2);
   solution->V2 = NULL;
   
   free(solution->V3);
   solution->V3 = NULL;

   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int UpdateSolution(sol *solution, char const *SolutionFile)
{
   return ReadSolutionFile(solution, SolutionFile);
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int WriteVU(sol *solution, char const *filename)
{
/* Variables */
   char           filename_ext[72];
   char           buffer[72];
   char           elType[72];
   char           elFrac[72];
   int            i;
   int            j;
   int            k;
   int            n;
   int            c;
   int            e1;
   int            e2;
   double         coeff;
   double         Bk[3][3];
   double         V1[3];
   double         V2[3];
   double         V3[3];
   double         V4[3];
   double         H[3][4];
   int            NbNode;
   int            NbVariable;
   int            ElNbNode;
   FILE          *fout;
   
   
/* Le nom du fichier a ouvrir */
   strcpy(filename_ext,filename);
   strcat(filename_ext,".vu"); 
   
/* Overture et ecriture du fichier */
   fout = NULL;
   fout = fopen(filename_ext,"w");
   if(fout == NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n",filename_ext);
      return EXIT_FAILURE;
   }

/* Ecriture de l'entete */
   fprintf(fout,"//Fichier pirate ecrit par sol2vu.\n");
   fprintf(fout,"\n");
/*   fprintf(fout,"\n"); */


/* Attribution du type d'element */
   if(solution->ElNbNode == 4 || solution->ElNbNode == 9 || solution->ElNbVect > 0)
   {
      NbNode   = solution->NbGeoNode; 
      ElNbNode = 4;

      // if(solution->ElNbDNode != 0)
      // {
      //    NbNode = solution->NbGeoNode + solution->NbElement*solution->ElNbDNode;
      //    ElNbNode = 4 + solution->ElNbDNode;
      // }
      strcpy(elType,"LagrTetra04");
   }
   else if(solution->ElNbNode == 5)
   {
      NbNode   = solution->NbNode;
      ElNbNode = solution->ElNbNode;
      // 
      // NbNode   = solution->NbGeoNode; 
      // ElNbNode = 4;
      // if(solution->ElNbDNode != 0)
      // {
      //    NbNode = solution->NbNode + solution->NbElement*solution->ElNbDNode;
      //    ElNbNode = solution->ElNbNode + solution->ElNbDNode;
      // }
      //if(solution->ElNbDNode != 0)
      //{
      //   NbNode = solution->NbNode;
      //   ElNbNode = solution->ElNbNode + solution->ElNbDNode;
      //}
      strcpy(elType,"LagrTetra05");
      // 
      // strcpy(elType,"LagrTetra04");

   }
   else if(solution->ElNbNode == 10)
   {
      NbNode   = solution->NbNode;
      ElNbNode = solution->ElNbNode;
      strcpy(elType,"LagrTetra10");
   }
   else if(solution->ElNbNode == 18)
   {
      NbNode   = solution->NbNode - 3*solution->NbElement;
      ElNbNode = 15;
      strcpy(elType,"LagrTetra15");
   }
   else
   {
      printf("Element non gere!\n");
      fclose(fout);
      return EXIT_FAILURE;
   }
   
/* Ecriture de la table des coordonnees */
   fprintf(fout,"CHAMP<double> Coord() =\n");
   fprintf(fout,"{\n");  
   
   for(i = 0; i < NbNode; i++)
   {
      fprintf(fout,"%16.15lE %16.15lE %16.15lE\n",solution->Coord[i][0],
              solution->Coord[i][1],solution->Coord[i][2]);
   }
   fprintf(fout,"};\n\n");
   
/* Ecriture de la table de connectivite */  
   fprintf(fout,"CHAMP<int> Connect() =\n");
   fprintf(fout,"{\n");

   for(i = 0; i < solution->NbElement; i++)
   {
      for(j = 0; j < ElNbNode-1; j++)
      {
         // if(j>=(solution->ElNbNode))
         // {
         //    fprintf(fout,"%i ",solution->Connect[i][j]+solution->NbNode-solution->ElNbDNode*solution->NbElement);
         // }
         // else
         // {
            fprintf(fout,"%i ",solution->Connect[i][j]);
         // }
      }
      // if(j>=(solution->ElNbNode))
      // {
      //    fprintf(fout,"%i\n",solution->Connect[i][j]+solution->NbNode-solution->ElNbDNode*solution->NbElement);
      // }
      // else
      // {
         fprintf(fout,"%i\n",solution->Connect[i][j]);
      // }
   }
   fprintf(fout,"};\n\n");
   
/* Ecriture du maillage */
   fprintf(fout,"MAILLAGE Mesh() =\n");
   fprintf(fout,"{\n");
   fprintf(fout,"ZONE Zone1(%s, Coord, Connect);\n",elType); 
   fprintf(fout,"};\n\n");
     
/* Ecriture des champs */
   for(i = 0; i < solution->NbVariable; i++)
   {  
      if(strcmp(solution->Variable[i].Interp,"NEDELECI0") == 0)
      {
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            solution->NbVal[j] = 0;
            solution->V1[j]    = 0.0;
            solution->V2[j]    = 0.0;
            solution->V3[j]    = 0.0;
         }

         for(k = 0; k < solution->NbElement; k++)
         {
/* Recuperation des coordonnees des sommets de l'element courant */
            for(n = 0; n < 3; n++)
            {
               V1[n] = solution->Coord[solution->Connect[k][0]-1][n];
               V2[n] = solution->Coord[solution->Connect[k][1]-1][n];
               V3[n] = solution->Coord[solution->Connect[k][2]-1][n];
               V4[n] = solution->Coord[solution->Connect[k][3]-1][n];
               
/* Initialisation de l'interpolation (ce n'est pas propre, mais...)*/  
               H[n][0] = 0.0;
               H[n][1] = 0.0;
               H[n][2] = 0.0;
               H[n][3] = 0.0;
            }
         
            for(n = 0; n < 6; n++)
            {
/* Reccuperation de l'indice */
               c = solution->Variable[i].ElNumbr[n]-1;
               c = solution->Connect[k][c]-1;
               c = solution->Variable[i].Numbr[c]-1;

/* Orientation */            
               e1 = solution->Renum[solution->Connect[k][edge[n][0]]-1];
               e2 = solution->Renum[solution->Connect[k][edge[n][1]]-1];
               coeff = solution->Data[c];
               if(e1 > e2) coeff = -coeff;
            
/* Interpolation */
               for(j = 0; j < 4; j++)
               {
                  H[0][j] += coeff*Nedelec1[j][n];
                  H[1][j] += coeff*Nedelec2[j][n]; 
                  H[2][j] += coeff*Nedelec3[j][n]; 
               }
            }
/* Transformation vers l'element courant */
            transform(V1,V2,V3,V4,Bk);
         
            for(j = 0; j < 4; j++)
            {
               solution->V1[solution->Connect[k][j]-1] += Bk[0][0]*H[0][j] + Bk[0][1]*H[1][j] + Bk[0][2]*H[2][j];
               solution->V2[solution->Connect[k][j]-1] += Bk[1][0]*H[0][j] + Bk[1][1]*H[1][j] + Bk[1][2]*H[2][j];
               solution->V3[solution->Connect[k][j]-1] += Bk[2][0]*H[0][j] + Bk[2][1]*H[1][j] + Bk[2][2]*H[2][j];
               
               solution->NbVal[solution->Connect[k][j]-1]++;
            }         
         }

/* Ecriture de la premiere composante du vecteur */
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"1");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"1");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V1[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
      
/* Ecriture de la seconde composante du vecteur */      
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"2");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"2");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V2[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
         
/* Ecriture de la troisieme composante du vecteur */      
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"3");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"3");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V3[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
      }
      else if(strcmp(solution->Variable[i].Interp,"NEDELECI0DG") == 0)
      {
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            solution->NbVal[j] = 0;
            solution->V1[j]    = 0.0;
            solution->V2[j]    = 0.0;
            solution->V3[j]    = 0.0;
         }

         for(k = 0; k < solution->NbElement; k++)
         {
/* Recuperation des coordonnees des sommets de l'element courant */
            for(n = 0; n < 3; n++)
            {
               V1[n] = solution->Coord[solution->Connect[k][0]-1][n];
               V2[n] = solution->Coord[solution->Connect[k][1]-1][n];
               V3[n] = solution->Coord[solution->Connect[k][2]-1][n];
               V4[n] = solution->Coord[solution->Connect[k][3]-1][n];



/* Initialisation de l'interpolation (ce n'est pas propre, mais...)*/  
               H[n][0] = 0.0;
               H[n][1] = 0.0;
               H[n][2] = 0.0;
               H[n][3] = 0.0;
            }

            for(n = 0; n < 6; n++)
            {
/* Reccuperation de l'indice */
           /*    c = solution->Variable[i].ElNumbr[n]-1;
               c = solution->Connect[k][n+4]-1;
               c = solution->Variable[i].Numbr[c]-1; */

/* Orientation */            
               e1 = solution->Renum[solution->Connect[k][edge[n][0]]-1];
               e2 = solution->Renum[solution->Connect[k][edge[n][1]]-1];
               c = solution->Variable[i].Numbr[6*k+n]-1;
              /* coeff = solution->Data[c];*/
               coeff = solution->Data[c];
               if(e1 > e2) coeff = -coeff;

/* Interpolation */
               for(j = 0; j < 4; j++)
               {
                  H[0][j] += coeff*Nedelec1[j][n];
                  H[1][j] += coeff*Nedelec2[j][n]; 
                  H[2][j] += coeff*Nedelec3[j][n]; 
               }
            }
/* Transformation vers l'element courant */
            transform(V1,V2,V3,V4,Bk);

            for(j = 0; j < 4; j++)
            {
               solution->V1[solution->Connect[k][j]-1] += Bk[0][0]*H[0][j] + Bk[0][1]*H[1][j] + Bk[0][2]*H[2][j];
               solution->V2[solution->Connect[k][j]-1] += Bk[1][0]*H[0][j] + Bk[1][1]*H[1][j] + Bk[1][2]*H[2][j];
               solution->V3[solution->Connect[k][j]-1] += Bk[2][0]*H[0][j] + Bk[2][1]*H[1][j] + Bk[2][2]*H[2][j];
               
               solution->NbVal[solution->Connect[k][j]-1]++;
            }       
  
         }

/* Ecriture de la premiere composante du vecteur */
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"1");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"1");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V1[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
            
/* Ecriture de la seconde composante du vecteur */      
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"2");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"2");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V2[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
         
/* Ecriture de la troisieme composante du vecteur */      
//          strcpy(buffer, solution->Variable[i].Name);
//          strcat(buffer,"3");
         fprintf(fout,"CHAMP<double> %s%s() =\n",solution->Variable[i].Name,"3");
         fprintf(fout,"{\n");
         for(j = 0; j < solution->NbGeoNode; j++)
         {
            fprintf(fout,"%16.15lE\n", solution->V3[j]/solution->NbVal[j]);
         }
         fprintf(fout,"};\n\n");
            

      }
      else
      {
         fprintf(fout,"CHAMP<double> %s() =\n",solution->Variable[i].Name);
         fprintf(fout,"{\n");
         
         if(strcmp(solution->Variable[i].Interp,"P1DISC") == 0)
         {
            for(j = 0; j < solution->NbElement; j++)
            {            
               coeff = 0.0;               
               coeff +=      solution->Data[solution->Variable[i].Numbr[                        j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[  solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[2*solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[3*solution->NbElement + j]-1];
               fprintf(fout,"%16.15lE ", coeff);
                             
               coeff = 0.0; 
               coeff +=      solution->Data[solution->Variable[i].Numbr[                        j]-1];
               coeff += 0.75*solution->Data[solution->Variable[i].Numbr[  solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[2*solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[3*solution->NbElement + j]-1];
               fprintf(fout,"%16.15lE ", coeff);
               
               coeff = 0.0; 
               coeff +=      solution->Data[solution->Variable[i].Numbr[                        j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[  solution->NbElement + j]-1];
               coeff += 0.75*solution->Data[solution->Variable[i].Numbr[2*solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[3*solution->NbElement + j]-1];
               fprintf(fout,"%16.15lE ", coeff);
               
               coeff = 0.0; 
               coeff +=      solution->Data[solution->Variable[i].Numbr[                        j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[  solution->NbElement + j]-1];
               coeff -= 0.25*solution->Data[solution->Variable[i].Numbr[2*solution->NbElement + j]-1];
               coeff += 0.75*solution->Data[solution->Variable[i].Numbr[3*solution->NbElement + j]-1];
               fprintf(fout,"%16.15lE\n", coeff);
            }
         }
         if(strcmp(solution->Variable[i].Interp,"P1OPT") == 0)   
         {
            for(j = 0; j < solution->NbElement; j++)
            { 
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[4*j    ]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[4*j + 1]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[4*j + 2]-1]);
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[4*j + 3]-1]);   
            }
         }
         else if(strcmp(solution->Variable[i].Interp,"P0DISC") == 0)
         {
            for(j = 0; j < solution->Variable[i].NumbrLen ; j++)
            {
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[j]-1]);
            }
         }
         else if(strcmp(solution->Variable[i].Interp,"P1LAGRDG") == 0)
         {
            for(j = 0; j < solution->NbElement; j++)
            {
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4  ]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4+1]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4+2]-1]);
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[j*4+3]-1]);        
            }
         }
         else if(strcmp(solution->Variable[i].Interp,"P2LAGRDG") == 0)
         {
            for(j = 0; j < solution->NbElement; j++)
            {
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4  ]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4+1]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4+2]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*4+3]-1]); 
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)  ]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)+1]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)+2]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)+3]-1]);
               fprintf(fout,"%16.15lE ", solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)+4]-1]);
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[j*6+4*(solution->NbElement)+5]-1]);
            }
         }
         else if(solution->Variable[i].NumbrLen > NbNode)
         {
            for(j = 0; j < solution->NbGeoNode; j++)
            {
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[j]-1]);
            }
         }       
         else
         {
            for(j = 0; j < solution->Variable[i].NumbrLen ; j++)
            {
               fprintf(fout,"%16.15lE\n",solution->Data[solution->Variable[i].Numbr[j]-1]);
            }
         }      
         fprintf(fout,"};\n\n");
      }
   }
   
   
/* Ecriture de la solution */
/* Ce n'est pas tout a fait au point... */
   fprintf(fout,"SOLUTION Solution() =\n");
   fprintf(fout,"{\n");
   
   for(i = 0; i < solution->NbVariable; i++)
   {   
      if(strcmp(solution->Variable[i].Interp,"NEDELECI0") == 0|| 
         strcmp(solution->Variable[i].Interp,"NEDELECI0DG") == 0)
      {
         strcpy(buffer, solution->Variable[i].Name);
         strcat(buffer,"1");
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect, Zone1);\n",buffer,buffer);
         
         strcpy(buffer, solution->Variable[i].Name);
         strcat(buffer,"2");
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect, Zone1);\n",buffer,buffer);
         
         strcpy(buffer, solution->Variable[i].Name);
         strcat(buffer,"3");
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect, Zone1);\n",buffer,buffer);
      }
      else if(strcmp(solution->Variable[i].Interp,"P1LAGRDG") == 0)
      {
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, , Zone1);\n",
               solution->Variable[i].Name,solution->Variable[i].Name);
      }
      else if(strcmp(solution->Variable[i].Interp,"P2LAGRDG") == 0)
      {
         fprintf(fout,"VARIABLE %s(LagrTetra10, %s, , Zone1);\n",
               solution->Variable[i].Name,solution->Variable[i].Name);
      }
      else if(strcmp(solution->Variable[i].Interp,"P1LAGR") == 0 || 
         strcmp(solution->Variable[i].Interp,"P1PLUS") == 0 ||
         solution->Variable[i].ElNumbrLen > ElNbNode )
      {
         if(solution->Variable[i].ElNumbrLen < ElNbNode)
         {
            fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect^%i%%%i, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name,
                    ElNbNode,solution->Variable[i].ElNumbrLen);
         }
         else if(solution->Variable[i].ElNumbrLen > ElNbNode)
         {
            if(ElNbNode > 4)
            {
               fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect^%i%%%i, Zone1);\n",
                       solution->Variable[i].Name,solution->Variable[i].Name,ElNbNode,4);
            }
            else
            {
               fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect, Zone1);\n",
                       solution->Variable[i].Name,solution->Variable[i].Name);
            }
         }
         else
         {
            fprintf(fout,"VARIABLE %s(LagrTetra04, %s, Connect, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name);
         }
      }
      else if(strcmp(solution->Variable[i].Interp,"P1BULLE") == 0)
      {
         if(solution->Variable[i].ElNumbrLen < ElNbNode)
         {
            fprintf(fout,"VARIABLE %s(LagrTetra05, %s, Connect^%i%%%i, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name,
                    ElNbNode,solution->Variable[i].ElNumbrLen);
         }
         else
         {
            fprintf(fout,"VARIABLE %s(LagrTetra05, %s, Connect, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name);
         }
      }
      else if(strcmp(solution->Variable[i].Interp,"P2LAGR") == 0 || 
              strcmp(solution->Variable[i].Interp,"H2LAGR") == 0 )
      {
         if(solution->Variable[i].ElNumbrLen < ElNbNode)
         {
            fprintf(fout,"VARIABLE %s(LagrTetra10, %s, Connect^%i%%%i, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name,
                    ElNbNode,solution->Variable[i].ElNumbrLen);
         }
         else
         {
            fprintf(fout,"VARIABLE %s(LagrTetra10, %s, Connect, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name);
         }
      }      
      else if(strcmp(solution->Variable[i].Interp,"P2PLUS") == 0)
      {
         if(solution->Variable[i].ElNumbrLen < ElNbNode)
         {
            fprintf(fout,"VARIABLE %s(LagrTetra15, %s, Connect^%i%%%i, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name,
                    ElNbNode,solution->Variable[i].ElNumbrLen);
         }
         else
         {
            fprintf(fout,"VARIABLE %s(LagrTetra15, %s, Connect, Zone1);\n",
                    solution->Variable[i].Name,solution->Variable[i].Name);
         }
      }
      else if(strcmp(solution->Variable[i].Interp,"P0DISC") == 0)
      {
         fprintf(fout,"VARIABLE %s(Tayl3D01, %s, ,Zone1);\n",
                 solution->Variable[i].Name,solution->Variable[i].Name);
      }
      else if(strcmp(solution->Variable[i].Interp,"P1DISC") == 0)
      {        
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, , Zone1);\n",
                 solution->Variable[i].Name,solution->Variable[i].Name);
      }
      else if(strcmp(solution->Variable[i].Interp,"P1OPT") == 0)
      {        
         fprintf(fout,"VARIABLE %s(LagrTetra04, %s, , Zone1);\n",
                 solution->Variable[i].Name,solution->Variable[i].Name);   
      }
      else
      {
         fclose(fout);
         return EXIT_FAILURE;
      }
   }
   fprintf(fout,"};\n\n");
   fprintf(fout,"// End\n");
   fclose(fout);
   fout = NULL;
   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int WriteVTK(sol *solution, char const *filename)
{
/* Variables */
   char           filename_ext[72];
   char           buffer[72];
   int            i;
   int            j;
   int            k;
   int            n;
   int            c;
   int            e1;
   int            e2;
   double         coeff;
   double         Bk[3][3];
   double         V1[3];
   double         V2[3];
   double         V3[3];
   double         V4[3];
   double         H[3][4];
   FILE          *fout; 

#ifdef VALIDATION
   FILE          *fdum;
   char           fdumname_ext[72];
   int const      dumorder[6] = {0,1,2,3,5,4};
   int            m;
#endif

   
/* TOUT EST EN P1 ET P0 */

/* Le nom du fichier a ouvrir */
   strcpy(filename_ext,filename);
   strcat(filename_ext,".vtk");

#ifdef VALIDATION  
   strcpy(fdumname_ext,filename);
   strcat(fdumname_ext,".txt");
   fdum = fopen(fdumname_ext,"w");
#endif  
   
   
/* Overture et ecriture du fichier */
   fout = NULL;
   fout = fopen(filename_ext,"w");
   if(fout == NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n",filename_ext);
      return EXIT_FAILURE;
   }

/* Ecriture de l'entete */
   fprintf(fout,"# vtk DataFile Version 2.0\n");
   fprintf(fout,"Solution\n");
   fprintf(fout,"ASCII\n\n");
   
/* Ecriture de la table des coordonnees geometriques */
   fprintf(fout,"DATASET UNSTRUCTURED_GRID\n");
   fprintf(fout,"POINTS %i float\n", solution->NbGeoNode);
   
   for(i = 0; i < solution->NbGeoNode; i++)
   {
      fprintf(fout,"%16.15lE %16.15lE %16.15lE\n",solution->Coord[i][0],
              solution->Coord[i][1],solution->Coord[i][2]);
   }
   fprintf(fout,"\n");
   
/* Ecriture de la table de connectivite */  
   fprintf(fout,"CELLS %i %i\n", solution->NbElement, 
           (solution->ElNbVertNode+1)*solution->NbElement);
     
   for(i = 0; i < solution->NbElement; i++)
   {
      fprintf(fout,"%i", solution->ElNbVertNode);
      for(j = 0; j < solution->ElNbVertNode; j++)
      {
         fprintf(fout," %i",solution->Connect[i][j]-1);
      }
      fprintf(fout,"\n");
   }
   fprintf(fout,"\n");
   
/* Type d'element */
   fprintf(fout,"CELL_TYPES %i\n",solution->NbElement);
   for(i = 0; i < solution->NbElement; i++)
   {
      fprintf(fout,"%i\n", 10);
   }
   fprintf(fout,"\n");

/* Petite analyse : on partitionne les variables a imprimee */  
   solution->NbCstVar  = 0;
   solution->NbDiscVar = 0;
   solution->NbCntVar  = 0;
   solution->NbEdgVar  = 0;
   for(i = 0; i < solution->NbVariable; i++)
   {
      if(strcmp(solution->Variable[i].Interp,"P0DISC") == 0)
      {
         solution->CstVar[solution->NbCstVar] = i;
         solution->NbCstVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"P1DISC") == 0)
      {
         solution->DiscVar[solution->NbDiscVar] = i;
         solution->NbDiscVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"P1LAGRDG") == 0) 
      {
         solution->DiscVar[solution->NbDiscVar] = i;
         solution->NbDiscVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"P2LAGRDG") == 0) 
      {
         solution->DiscVar[solution->NbDiscVar] = i;
         solution->NbDiscVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"P1OPT") == 0)
      {
         solution->CstVar[solution->NbCstVar] = i;
         solution->NbCstVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"NEDELECI0") == 0)
      {
         solution->EdgVar[solution->NbEdgVar] = i;
         solution->NbEdgVar++;
      }
      else if(strcmp(solution->Variable[i].Interp,"NEDELECI0DG") == 0)
      {
         solution->EdgVar[solution->NbEdgVar] = i;
         solution->NbEdgVar++;
      }
      else
      {
         solution->CntVar[solution->NbCntVar] = i;
         solution->NbCntVar++;
      }
   }
     
/* Ecriture de la solution par variable */   
/* Les variables continues */   
   fprintf(fout,"POINT_DATA %i\n", solution->NbGeoNode);
   for(i = 0; i < solution->NbCntVar; i++)
   {
      fprintf(fout,"SCALARS %s float\n", solution->Variable[solution->CntVar[i]].Name);
      fprintf(fout,"LOOKUP_TABLE default\n");
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         fprintf(fout,"%16.15lE\n", solution->Data[solution->Variable[solution->CntVar[i]].Numbr[j]-1]);
      }
   }
   
/* Les variables vectorielles */   
   for(i = 0; i < solution->NbEdgVar; i++)
   {
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         solution->NbVal[j] = 0;
         solution->V1[j]    = 0.0;
         solution->V2[j]    = 0.0;
         solution->V3[j]    = 0.0;
      }

      for(k = 0; k < solution->NbElement; k++)
      {
         /* Recuperation des coordonnees des sommets de l'element courant */
         for(n = 0; n < 3; n++)
         {
            V1[n] = solution->Coord[solution->Connect[k][0]-1][n];
            V2[n] = solution->Coord[solution->Connect[k][1]-1][n];
            V3[n] = solution->Coord[solution->Connect[k][2]-1][n];
            V4[n] = solution->Coord[solution->Connect[k][3]-1][n];
            
         /* Initialisation de l'interpolation (ce n'est pas propre, mais...)*/  
            H[n][0] = 0.0;
            H[n][1] = 0.0;
            H[n][2] = 0.0;
            H[n][3] = 0.0;
         }
         
         for(n = 0; n < 6; n++)
         {

            if(strcmp(solution->Variable[solution->EdgVar[i]].Interp,"NEDELECI0") == 0)
            {
         /* Reccuperation de l'indice */
               c = solution->Variable[solution->EdgVar[i]].ElNumbr[n]-1;
               c = solution->Connect[k][c]-1;
               c = solution->Variable[solution->EdgVar[i]].Numbr[c]-1;
            }
            else if(strcmp(solution->Variable[solution->EdgVar[i]].Interp,"NEDELECI0DG") == 0)
            {
         /* Reccuperation de l'indice */
               c = solution->Variable[solution->EdgVar[i]].ElNumbr[n]-1;
               c = solution->Connect[k][c]-1;
               c = solution->Variable[solution->EdgVar[i]].Numbr[c]-1;
               /* c = solution->Variable[solution->EdgVar[i]].Numbr[6*k+n]-1;*/
            }
         /* Orientation */            
            e1 = solution->Renum[solution->Connect[k][edge[n][0]]-1];
            e2 = solution->Renum[solution->Connect[k][edge[n][1]]-1];
            coeff = solution->Data[c];
            if(e1 > e2) coeff = -coeff;
          
         /* Interpolation */
            for(j = 0; j < 4; j++)
            {
               H[0][j] += coeff*Nedelec1[j][n];
               H[1][j] += coeff*Nedelec2[j][n]; 
               H[2][j] += coeff*Nedelec3[j][n]; 
            }

#ifdef VALIDATION
            m = dumorder[n];
            if(strcmp(solution->Variable[solution->EdgVar[i]].Interp,"NEDELECI0") == 0)
            {
            /* Reccuperation de l'indice */
               c = solution->Variable[solution->EdgVar[i]].ElNumbr[m]-1;
               c = solution->Connect[k][c]-1;
               c = solution->Variable[solution->EdgVar[i]].Numbr[c]-1;
            }
            else if(strcmp(solution->Variable[solution->EdgVar[i]].Interp,"NEDELECI0DG") == 0)
            {
         /* Reccuperation de l'indice */
               c = solution->Variable[solution->EdgVar[i]].Numbr[6*k+n]-1;
            }

            /* Orientation */            
            e1 = solution->Renum[solution->Connect[k][edge[m][0]]-1];
            e2 = solution->Renum[solution->Connect[k][edge[m][1]]-1];
            coeff = solution->Data[c];
            if(e1 > e2) coeff = -coeff;
            fprintf(fdum,"%16.15lE ", coeff);
#endif          
         }
         
#ifdef VALIDATION         
         fprintf(fdum,"\n");
#endif         
         /* Transformation vers l'element courant */
         transform(V1,V2,V3,V4,Bk);
         
         for(j = 0; j < 4; j++)
         {
            solution->V1[solution->Connect[k][j]-1] += Bk[0][0]*H[0][j] + Bk[0][1]*H[1][j] + Bk[0][2]*H[2][j];
            solution->V2[solution->Connect[k][j]-1] += Bk[1][0]*H[0][j] + Bk[1][1]*H[1][j] + Bk[1][2]*H[2][j];
            solution->V3[solution->Connect[k][j]-1] += Bk[2][0]*H[0][j] + Bk[2][1]*H[1][j] + Bk[2][2]*H[2][j];
            
            solution->NbVal[solution->Connect[k][j]-1]++;
         }         
      }

/* Ecriture de la premiere composante du vecteur */
//       strcpy(buffer, solution->Variable[solution->EdgVar[i]].Name);
//       strcat(buffer,"1");
      fprintf(fout,"SCALARS %s%s float\n", solution->Variable[solution->EdgVar[i]].Name, "1");
      fprintf(fout,"LOOKUP_TABLE default\n");
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         fprintf(fout,"%16.15lE\n", solution->V1[j]/solution->NbVal[j]);
      }
      
/* Ecriture de la seconde composante du vecteur */      
//       strcpy(buffer, solution->Variable[solution->EdgVar[i]].Name);
//       strcat(buffer,"2");
      fprintf(fout,"SCALARS %s%s float\n", solution->Variable[solution->EdgVar[i]].Name, "2");
      fprintf(fout,"LOOKUP_TABLE default\n");
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         fprintf(fout,"%16.15lE\n", solution->V2[j]/solution->NbVal[j]);
      }
      
/* Ecriture de la troisieme composante du vecteur */      
//       strcpy(buffer, solution->Variable[solution->EdgVar[i]].Name);
//       strcat(buffer,"3");
      fprintf(fout,"SCALARS %s%s float\n", solution->Variable[solution->EdgVar[i]].Name, "3");
      fprintf(fout,"LOOKUP_TABLE default\n");
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         fprintf(fout,"%16.15lE\n", solution->V3[j]/solution->NbVal[j]);
      }
   }   

/* Les variables P1DISC -> P1LAGR (C'est de la triche...)*/
   for(i = 0; i < solution->NbDiscVar; i++)
   {
      fprintf(fout,"SCALARS %s float\n", solution->Variable[solution->DiscVar[i]].Name);
      fprintf(fout,"LOOKUP_TABLE default\n");
                 
/* Calcul de la moyenne aux noeuds geometriques */ 
      for(j = 0; j < solution->NbGeoNode; j++) 
      {
         solution->Val[j]   = 0.0;
         solution->NbVal[j] = 0;
      }

      if(strcmp(solution->Variable[solution->DiscVar[i]].Interp,"P1DISC") == 0)
      {
         for(j = 0; j < solution->NbElement; j++)
         {
            solution->Val[solution->Connect[j][0]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[j]-1];
            solution->Val[solution->Connect[j][0]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][0]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[2*solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][0]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[3*solution->NbElement + j]-1];
            solution->NbVal[solution->Connect[j][0]-1]++;
            
            solution->Val[solution->Connect[j][1]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[j]-1];
            solution->Val[solution->Connect[j][1]-1] += 0.75*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][1]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[2*solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][1]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[3*solution->NbElement + j]-1];
            solution->NbVal[solution->Connect[j][1]-1]++;
            
            solution->Val[solution->Connect[j][2]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[j]-1];
            solution->Val[solution->Connect[j][2]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][2]-1] += 0.75*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[2*solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][2]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[3*solution->NbElement + j]-1];
            solution->NbVal[solution->Connect[j][2]-1]++;
            
            solution->Val[solution->Connect[j][3]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[j]-1];
            solution->Val[solution->Connect[j][3]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][3]-1] -= 0.25*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[2*solution->NbElement + j]-1];
            solution->Val[solution->Connect[j][3]-1] += 0.75*solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[3*solution->NbElement + j]-1];
            solution->NbVal[solution->Connect[j][3]-1]++;
         }
      }
      else if(strcmp(solution->Variable[solution->DiscVar[i]].Interp,"P1LAGRDG") == 0) 
      {
         for(j = 0; j < solution->NbElement; j++)
         {
            solution->Val[solution->Connect[j][0]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j]-1];
            solution->NbVal[solution->Connect[j][0]-1]++;
            solution->Val[solution->Connect[j][1]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 1]-1];
            solution->NbVal[solution->Connect[j][1]-1]++;
            solution->Val[solution->Connect[j][2]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 2]-1];
            solution->NbVal[solution->Connect[j][2]-1]++;
            solution->Val[solution->Connect[j][3]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 3]-1];
            solution->NbVal[solution->Connect[j][3]-1]++;
         }
      }
      else if(strcmp(solution->Variable[solution->DiscVar[i]].Interp,"P2LAGRDG") == 0) 
      {
         for(j = 0; j < solution->NbElement; j++)
         {
            solution->Val[solution->Connect[j][0]-1] +=      solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j]-1];
            solution->NbVal[solution->Connect[j][0]-1]++;
            solution->Val[solution->Connect[j][1]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 1]-1];
            solution->NbVal[solution->Connect[j][1]-1]++;
            solution->Val[solution->Connect[j][2]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 2]-1];
            solution->NbVal[solution->Connect[j][2]-1]++;
            solution->Val[solution->Connect[j][3]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 3]-1];
            solution->NbVal[solution->Connect[j][3]-1]++;
            solution->Val[solution->Connect[j][4]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)]-1];
            solution->NbVal[solution->Connect[j][4]-1]++;
            solution->Val[solution->Connect[j][5]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)+1]-1];
            solution->NbVal[solution->Connect[j][5]-1]++;
            solution->Val[solution->Connect[j][6]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)+2]-1];
            solution->NbVal[solution->Connect[j][6]-1]++;
            solution->Val[solution->Connect[j][7]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)+3]-1];
            solution->NbVal[solution->Connect[j][7]-1]++;
            solution->Val[solution->Connect[j][8]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)+4]-1];
            solution->NbVal[solution->Connect[j][8]-1]++;
            solution->Val[solution->Connect[j][9]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[6*j + 4*(solution->NbElement)+5]-1];
            solution->NbVal[solution->Connect[j][9]-1]++;
         }
      }
      else
      {
         for(j = 0; j < solution->NbElement; j++)
         {
            solution->Val[solution->Connect[j][0]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j    ]-1];
            solution->NbVal[solution->Connect[j][0]-1]++;
            
            solution->Val[solution->Connect[j][1]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 1]-1];
            solution->NbVal[solution->Connect[j][1]-1]++;
            
            solution->Val[solution->Connect[j][2]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 2]-1];
            solution->NbVal[solution->Connect[j][2]-1]++;
            
            solution->Val[solution->Connect[j][3]-1] += solution->Data[solution->Variable[solution->DiscVar[i]].Numbr[4*j + 3]-1];
            solution->NbVal[solution->Connect[j][3]-1]++;
         }
      }
  
      for(j = 0; j < solution->NbGeoNode; j++)
      {
         fprintf(fout,"%16.15lE\n", solution->Val[j]/solution->NbVal[j]);
      }
   }
   
/* Les variables P0DISC */
   if(solution->NbCstVar > 0) 
   {
      fprintf(fout,"\n");
      fprintf(fout,"CELL_DATA %i\n",solution->NbElement);
      
      for(i = 0; i < solution->NbCstVar; i++)
      {   
         fprintf(fout,"SCALARS %s float\n", solution->Variable[solution->CstVar[i]].Name);
         fprintf(fout,"LOOKUP_TABLE default\n");
         
         if(strcmp(solution->Variable[solution->CstVar[i]].Interp,"P0DISC") == 0)
         {
            for(j = 0; j < solution->NbElement; j++)
            {
               fprintf(fout,"%16.15lE\n", solution->Data[solution->Variable[solution->CstVar[i]].Numbr[j]-1]);
            }
         }
         else
         {
            for(j = 0; j < solution->NbElement; j++)
            {
               coeff =  solution->Data[solution->Variable[solution->CstVar[i]].Numbr[4*j    ]-1];
               coeff += solution->Data[solution->Variable[solution->CstVar[i]].Numbr[4*j + 1]-1];
               coeff += solution->Data[solution->Variable[solution->CstVar[i]].Numbr[4*j + 2]-1];
               coeff += solution->Data[solution->Variable[solution->CstVar[i]].Numbr[4*j + 3]-1];
               coeff *= 0.25;
               
               fprintf(fout,"%16.15lE\n", coeff);
            }
         }
      }
   }
   fclose(fout);
   fout = NULL;
   
#ifdef VALIDATION
   fclose(fdum);
#endif
   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/

            /* Implementation des fonctions de services */ 

/*====================================================================*/
/* Structure de donnees var                                           */
/*====================================================================*/
int NewVariable(var *Variable, FILE *fin)
{
/* Variables */
   int            i;
   int            err;
   
/* ASSERTION : Le pointeur fin est bien situe dans le fichier. */   
   
/* Allocation et remplissage d'une variable */   
   err = fscanf(fin,"%s", Variable->Name);
   if(err != EOF) err = fscanf(fin,"%s", Variable->Interp);
   if(err != EOF) err = fscanf(fin,"%i", &Variable->ElNumbrLen);   
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier *.var.\n");
      return EXIT_FAILURE;
   }
   
   Variable->ElNumbr = (int *) calloc(Variable->ElNumbrLen, sizeof(int));
   if(Variable->ElNumbr == NULL) return EXIT_FAILURE;
   
   for(i = 0; i < Variable->ElNumbrLen; i++)
   {
      err = fscanf(fin,"%i", &Variable->ElNumbr[i]);
      if(err == EOF)
      {
         printf("Atteinte inattendue de la fin du fichier *.var.\n");
         return EXIT_FAILURE;
      }  
   }
   
   err = fscanf(fin,"%i", &Variable->NumbrLen); 
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier *.var.\n");
      return EXIT_FAILURE;
   }
   
   Variable->Numbr = (int *) calloc(Variable->NumbrLen, sizeof(int));
   if(Variable->Numbr == NULL) return EXIT_FAILURE;
   
   for(i = 0; i < Variable->NumbrLen; i++)
   {
      err = fscanf(fin,"%i", &Variable->Numbr[i]);
      if(err == EOF)
      {
         printf("Atteinte inattendue de la fin du fichier *.var.\n");
         return EXIT_FAILURE;
      }
   }
   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int FreeVariable(var *Variable)
{
/* Retour rapide */
   if(Variable == NULL) return EXIT_SUCCESS;
   
/* Desallocation et remise a zero */
   Variable->Name[0]   = '\0';
   Variable->Interp[0] = '\0';
   
   free(Variable->ElNumbr);
   Variable->ElNumbrLen = 0;
   Variable->ElNumbr    = NULL;
   
   free(Variable->Numbr);
   Variable->NumbrLen = 0;
   Variable->Numbr    = NULL;
   
   return EXIT_SUCCESS;   
}
/*====================================================================*/
/* Structure de donnee sol                                            */
/*====================================================================*/
int ReadVariableFile(sol *solution, char const *VariableFile)
{
/* Variables */
   FILE          *fin;
   int            i; 
   int            j;
   int            err;   
   
/* Corps de la fonction  */
   fin = NULL;
   fin = fopen(VariableFile,"r");
   if (fin==NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n", VariableFile);
      return EXIT_FAILURE;
   }
   
/* ASSERTION : Le fichier a le bon format. */

/* On se place au debut */
   rewind(fin);
   
/* Lecture du fichier variable */
   err = fscanf(fin,"%s", solution->ElType);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbVect);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbDNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbDVect);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbVertNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbEdgeNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbFaceNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbIntNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbEdgeVect);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbFaceVect);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbVertDNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbEdgeDNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbFaceDNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbIntDNode);
   if(err != EOF) err = fscanf(fin,"%i", &solution->ElNbEdgeDVect);
   if(err != EOF) err = fscanf(fin,"%i", &solution->NbVariable);  
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier %s.\n", VariableFile);
      fclose(fin);
      return EXIT_FAILURE;
   }  
   
   if(solution->NbVariable <= 0)
   {
      fclose(fin);
      return EXIT_FAILURE;
   }
   
/* Allocation et remplissage */
   solution->Variable = (var *) calloc(solution->NbVariable, sizeof(var));
   if(solution->Variable == NULL) return EXIT_FAILURE;
   
   for(i = 0; i < solution->NbVariable; i++)
   {     
      err = NewVariable(&solution->Variable[i], fin);
      if(err != EXIT_SUCCESS)
      {
         printf("Echec de la creation d'une nouvelle variable.\n");
         fclose(fin);
         return EXIT_FAILURE;
      }  
   }
   
   fclose(fin);
   fin = NULL;
   return EXIT_SUCCESS;   
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int ReadCoordFile(sol *solution, char const *CoordFile)
{
/* Variables */
   FILE          *fin;
   fpos_t         bkp;
   int            i; 
   int            err;  
   
   int            idum;
   double         ddum;
   double         ddum1;
   double         ddum2;
   double         ddum3;
   
/* Corps de la fonction */ 
   fin = NULL;
   fin = fopen(CoordFile,"r");
   if (fin==NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n",CoordFile);
      return EXIT_FAILURE;
   }
   
/* ASSERTION : Le fichier a le bon format. */

/* On se place au debut */
   rewind(fin);
   
/* Lecture du nombre de points */
   err = fscanf(fin,"%i",&solution->NbNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbGeoNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbEdgeNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbFaceNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbIntNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbGeoDNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbEdgeDNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbFaceDNode);
   if(err != EOF) err = fscanf(fin,"%i",&solution->NbIntDNode);
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier %s.\n", CoordFile);
      fclose(fin);
      return EXIT_FAILURE;
   }  
     
   if(solution->NbNode <= 0)
   {
      fclose(fin);
      return EXIT_FAILURE;
   }
   
/* Allocation et remplissage */
   solution->Coord = (double **) calloc(solution->NbNode, sizeof(double *));
   if(solution->Coord == NULL) return EXIT_FAILURE;
   solution->Renum = (int *) calloc(solution->NbNode,sizeof(int));
   if(solution->Renum == NULL) return EXIT_FAILURE;
   
// Test de lecture c'est incertain comme test, mais c'est temporaire.
   fgetpos (fin, &bkp);
   err = fscanf(fin, "%i", &idum); 
   fsetpos (fin, &bkp);
   err = fscanf(fin, "%lE", &ddum); 
   fsetpos (fin, &bkp);
   err = -1;
   if((double)idum == ddum) err = 0;  

// Lecture appropriee
   if(err == 0) 
   {
      for(i = 0; i < solution->NbNode; i++)
      {
         solution->Coord[i] = (double *) calloc(3, sizeof(double));
         if(solution->Coord[i] == NULL)
         {
            fclose(fin);
            return EXIT_FAILURE;
         }       
         err = fscanf(fin, "%i %lE %lE %lE", &solution->Renum[i], &solution->Coord[i][0], 
                     &solution->Coord[i][1], &solution->Coord[i][2]);
         if(err == EOF)
         {
            printf("Atteinte inattendue de la fin du fichier %s.\n",CoordFile);
            fclose(fin);
            return EXIT_FAILURE;
         }
      }
   }
   else
   {
      for(i = 0; i < solution->NbNode; i++)
      {
         solution->Coord[i] = (double *) calloc(3, sizeof(double));
         if(solution->Coord[i] == NULL)
         {
            fclose(fin);
            return EXIT_FAILURE;
         }       
         err = fscanf(fin, "%lE %lE %lE", &solution->Coord[i][0], 
                     &solution->Coord[i][1], &solution->Coord[i][2]);
         solution->Renum[i] = i-1; 
         if(err == EOF)
         {
            printf("Atteinte inattendue de la fin du fichier %s.\n",CoordFile);
            fclose(fin);
            return EXIT_FAILURE;
         }
      }
   }
   
   fclose(fin);
   fin = NULL;
   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int ReadConnectFile(sol *solution, char const *ConnectFile)
{
/* Variables */
   FILE          *fin;
   int            i; 
   int            j;
   int            err;

/* Corps de la fonction */  
   fin = NULL;
   fin = fopen(ConnectFile,"r");
   if (fin==NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n",ConnectFile);
      return EXIT_FAILURE;
   }
 
/* ASSERTION : Le fichier a le bon format. */
   
/* On se place au debut */
   rewind(fin);
   
/* Lecture du nombre d'elements */
   err = fscanf(fin,"%i %i %i %i %i",&solution->NbElement,&solution->NbElNode,&solution->ElNbVect,&solution->ElNbDNode,&solution->ElNbDVect);
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier %s.\n",ConnectFile);
      fclose(fin);
      return EXIT_FAILURE;
   }  
   
   if(solution->NbElement <= 0 || solution->NbElNode <= 0 || solution->ElNbVect < 0 || solution->ElNbDVect < 0)
   {
      fclose(fin);
      return EXIT_FAILURE;
   }
   
/* Allocation et remplissage */
   solution->Connect = (int **) calloc(solution->NbElement, sizeof(int *));
   if(solution->Connect == NULL) return EXIT_FAILURE;
   
   for(i = 0; i < solution->NbElement; i++)
   {
      solution->Connect[i] = (int *) calloc(solution->ElNbNode + solution->ElNbVect + solution->ElNbDNode + solution->ElNbDVect, sizeof(int));
      if(solution->Connect[i] == NULL)
      {
         fclose(fin);
         return EXIT_FAILURE;
      }
         
      for(j = 0; j < solution->ElNbNode + solution->ElNbVect + solution->ElNbDNode + solution->ElNbDVect; j++)
      {
         err = fscanf(fin, "%i", &solution->Connect[i][j]);
         if(err == EOF)
         {
            printf("Atteinte inattendue de la fin du fichier %s.\n", ConnectFile);
            fclose(fin);
            return EXIT_FAILURE;
         }  
      }
   }
   
   fclose(fin);
   fin = NULL;
   return EXIT_SUCCESS;
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int ReadSolutionFile(sol *solution, char const *SolutionFile)
{
/* Variables */
   FILE          *fin;
   int            i; 
   int            n;
   int            err;
   
/* Corps de la fonction */  
   fin = NULL;
   fin = fopen(SolutionFile,"r");
   if (fin==NULL)
   {
      printf("Impossible d'ouvrir le fichier %s.\n",SolutionFile);
      return EXIT_FAILURE;
   }
   
/* ASSERTION : Le fichier a le bon format. */ 
   
/* On se place au debut */
   rewind(fin);
   
/* Lecture du fichier solution */
/* L'entete */
   err = fscanf(fin,"%i",&solution->iterNb);
  
/* Degres de liberte */
   err = fscanf(fin,"%i", &solution->NbDof);
   if(err != EOF) err = fscanf(fin,"%i", &solution->NbOptDof);
   if(err == EOF)
   {
      printf("Atteinte inattendue de la fin du fichier %s.\n", SolutionFile);
      fclose(fin);
      return EXIT_FAILURE;
   }  

   if(solution->NbDof <= 0 || solution->NbOptDof < 0)
   {
      fclose(fin);
      return EXIT_FAILURE;
   }
   
   n = solution->NbDof + solution->NbOptDof;
/* Allocation si necessaire */   
   if(solution->Data == NULL)
   {
      solution->Data = (double *) calloc(n,sizeof(double));
      if(solution->Data ==NULL)
      {
         fclose(fin);
         return EXIT_FAILURE;
      }
   }
/* Remplissage */       
   for(i = 0; i < n; i++)
   {
      err = fscanf(fin,"%lE",&solution->Data[i]);
      if(err == EOF)
      {
         printf("Atteinte inattendue de la fin du fichier %s.\n", SolutionFile);
         fclose(fin);
         return EXIT_FAILURE;
      }  
   }
   
   fclose(fin);
   fin = NULL;
   return EXIT_SUCCESS;   
}
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
