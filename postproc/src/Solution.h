#ifndef SOLUTION_H
#define SOLUTION_H

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdbool.h>

/* Option de compilation */
/* VERBOSE 1 => Le code ecrit quel fichier est en traitement et les   */
/*              message d'erreur.                                     */
/* VERBOSE 0 => Le code n'ecrit que les messages d'erreur.            */
#define VERBOSE 1

/*====================================================================*/
/* Structures de donnees                                              */
/*====================================================================*/
typedef struct
{
   char              Name[32];
   char              Interp[32];
   
   int               ElNumbrLen;
   int              *ElNumbr;
   
   int               NumbrLen;
   int              *Numbr;
} var;
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
typedef struct
{
   char           ElType[32];
   int            ElNbNode;
   int            ElNbVertNode;
   int            ElNbEdgeNode;
   int            ElNbFaceNode;
   int            ElNbIntNode;   
   int            ElNbVect;
   int            ElNbEdgeVect;
   int            ElNbFaceVect;
   int            ElNbDNode;
   int            ElNbVertDNode;
   int            ElNbEdgeDNode;
   int            ElNbFaceDNode;
   int            ElNbIntDNode;
   int            ElNbDVect;
   int            ElNbEdgeDVect;


   int            NbNode;
   int            NbGeoNode;
   int            NbEdgeNode;
   int            NbFaceNode;
   int            NbIntNode;
   int            NbGeoDNode;
   int            NbEdgeDNode;
   int            NbFaceDNode;
   int            NbIntDNode;
   double       **Coord;
   int           *Renum;
   
   int            NbElement;
   int            NbElNode;
   int          **Connect;
   
   int            NbVariable;
   var           *Variable;
   
   
   int            iterNb;
   int            NbDof;
   int            NbOptDof;
   double        *Data;
      
/* Tableau de travail */
   int           *NbVal;
   double        *Val; 
   
   int            NbCntVar;
   int           *CntVar;
   
   int            NbEdgVar;
   int           *EdgVar;
   
   int            NbCstVar;
   int           *CstVar;
   
   int            NbDiscVar;
   int           *DiscVar;
   
   double        *V1;
   double        *V2;
   double        *V3;
} sol;
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
int NewSolution(sol *solution, char const *CoordFile, char const *ConnectFile, 
                char const *VariableFile, char const *SolutionFile);
int UpdateSolution(sol *solution, char const *SolutionFile);

int WriteVU(sol *solution, char const *filename);
int WriteVTK(sol *solution, char const *filename);
/* int WriteTEC(sol *solution, char const *filename); */

int FreeSolution(sol *solution);
/*====================================================================*/
/*                                                                    */
/*====================================================================*/
#endif  /* SOLUTION_H */
