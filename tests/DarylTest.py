#!/usr/bin/python
# -*- coding: utf-8 -*-
import os
import sys
import time
import rules
from math import sqrt, pow, fabs

# Compilation 
def CompileProblem(problem, equation):
	command = 'cd ' + problem + '; make ' + equation 
	os.system(command)

# Résolution
def SolveProblem(problem):
	command = 'cd ' + problem + '; ./bin/Daryl.py 8 ' + problem + '.data ' + problem + '.mesh'
	os.system(command)

# Comparaison
def CompareProblemSolution(problem, res):
	refpath  = './' + problem +'/ref/'
	solpath  = './' + problem +'/sol/'
	
	solution = os.listdir(refpath)
 
 	for i in range(len(solution)):
		basename = solution[i].split('.')[0]
		ref = open(refpath+solution[i],'r')
		command = 'gunzip ' + solpath + basename + '.sol.gz'
		os.system(command)
		sol = open(solpath+basename+'.sol','r')

		idum = ref.readline()
		nref = int(ref.readline())
		idum = ref.readline()
		
		idum = sol.readline()
		nsol = int(sol.readline())
		idum = sol.readline()
		
		if(nref != nsol):
			res.write('La longueur des solutions est non conforme.\n')
		else:
			dsum   = 1.0
			dscale = 0.0
			for j in range(nref):
				dabsx = fabs(float(ref.readline()) - float(sol.readline()))
				if(dabsx != 0.0):
					if(dscale < dabsx):
						dsum   = 1.0 + dsum*(dscale/dabsx)*(dscale/dabsx)
						dscale = dabsx
					else:
						dsum   = dsum + (dabsx/dscale)*(dabsx/dscale)
			norm = dscale*sqrt(dsum)
			res.write('La distance entre les ' + basename + ' est ' + str(norm) + '.\n')
			
		ref.close()
		sol.close()
		
# On efface les solutions 
	os.system('rm -rf ' + solpath)
	

# Programme principal
def DarylTestMain():

	os.remove('compare.res')
	NSProblem     = ['poisplan', 'poisplan_debit', 'stokesXMini', 'stokesXP2PP1', 'stokesYP1PP0', 'stokesZP2P1']#'poisplan_heat']
	NSEquation    = ['problem' , 'problem'       , 'problem'    , 'problem'     , 'problem'     , 'problem'    ]
	
	HTProblem     = ['heat'   , 'heatUnstdDiff', 'heatConvect']#, 'boussNatConv']
	HTEquation    = ['problem', 'problem'      , 'problem'    ]#, 'problem'     ]

	TRProblem     = ['hyperConvect', 'hyperMass', 'hyperUnstd', 'hyperConvectDG', 'hyperMassDG', 'hyperUnstdDG', 'DGPeriodicNodP1', 'DGPeriodicNodP2']
	TREquation    = ['problem'     , 'problem'  , 'problem'    ,'problem'        , 'problem'    , 'problem'    , 'problem'        , 'problem'        ]

	PMProblem     = ['darcy'    , 'darcyTransport']
	PMEquation    = ['problem'  , 'problem'       ]
	
	MXProblem     = ['maxwell', 'maxwellDGP1P1', 'maxwellDGP2P1', 'maxwellDGP2P2', 'maxwellDGN1N1', 'ampere' , 'ampere_current', 'DGPeriodicNed']
	MXEquation    = ['problem', 'problem'      , 'problem'      , 'problem'      , 'problem'      , 'problem', 'problem'       , 'problem'      ]
	
	MixedProblem  = ['pois2fluids', 'pois2fluidsDG', 'pois3fluids', 'pois3fluidsDG', 'laplace', 'poisVisco', 'poisViscoDG', 'poisViscoUnstdDG', 'laplaceVN', 'laplaceVNConfLog', 'poisViscoDGConfLog']#['hartmann', 'laplace']
	MixedEquation = ['problem'    , 'problem'      , 'problem'    , 'problem'      , 'problem', 'problem'  , 'problem'    , 'problem'		  , 'problem'  , 'problem'		   , 'problem'           ]#['problem' , 'problem']
	
	problem  = []
	equation = []
	
	problem  = problem  + NSProblem
	equation = equation + NSEquation
	
	problem  = problem  + HTProblem
	equation = equation + HTEquation

	problem  = problem  + TRProblem
	equation = equation + TREquation

	problem  = problem  + PMProblem
	equation = equation + PMEquation
	
	problem  = problem  + MXProblem
	equation = equation + MXEquation
	
	problem  = problem  + MixedProblem
	equation = equation + MixedEquation
	
	res = open('compare.res','w')
	
	for i in range(len(problem)):
		CompileProblem(problem[i], equation[i])
		SolveProblem(problem[i])
		
		command = 'cd ' + problem[i] + '; make purge; rm Daryl.*'
		os.system(command)
		
		res.write('Problem test : ' + problem[i] +'\n')
		CompareProblemSolution(problem[i], res)
		res.write('\n')
		
	res.close()
	
	return 0

# On lance le tout
DarylTestMain()
