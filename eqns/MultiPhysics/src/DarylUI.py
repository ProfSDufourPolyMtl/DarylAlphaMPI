#!/usr/bin/python

import sys
import urwid
import urwid.raw_display
import rules

Blank = urwid.Divider()
BlankTitle = urwid.Text( [('important',"")])

#========================================================================================#
#                                                                                        #
#========================================================================================#
class DarylDisplay:
# SELECTION DES COULEUR DE L'INTERFACE
	palette = [
		('body',         'white',      'black', 'standout'),
		('header',       'black',      'light gray',   'bold'),
		('footer',       'black',      'light gray',  'bold'),
		('title',       'light green',      'black',  'bold'),
		('important','light blue','black',('standout','underline')),
		('warning','light red','black',('standout','underline')),
		('button normal', 'white',      'black', 'standout'),
		('button select', 'white',      'black'),
		('button disabled','light gray','black'),
		('subtitle','light gray','black'),
		('checkbox','white','black'),
		('disabled','dark gray','black'),
		('edit',         'white',      'black')
		]
		
# FONCTION POUR LA CREATION DE BOUTTON RADIO ACTIFS ET INACTIFS
	def create_radio_button(self, group, label, state, fn):
		w = urwid.RadioButton(group, label, state, on_state_change=fn)
		w = urwid.AttrWrap(w, 'button normal', 'button select')
		return w

	def create_disabled_radio_button(self, label):
		w = urwid.Text("( ) " + label + " (a venir)")
		w = urwid.AttrWrap(w, 'button disabled')
		return w
		
# CREATION D'UN ESPACE D'EDITION
	def create_edit(self, label, text, fn):
		w = urwid.Edit(label, text)
		urwid.connect_signal(w, 'change', fn)
		fn(w, text)
		w = urwid.AttrWrap(w, 'edit')
		return w
		
		
#======================================================================#	
# FONCTIONS POUR LA GESTION DES EVENEMENTS DANS UNE ZONE D'EDITION DONNEE
	def edit_filename_event(self, w, text):
		self.dataFilename = text
		
# INITIALISATION DU CONTENU DU FICHIER DATA
	def initDataFile(self):
		self.dataFilename   = ''
		
# CHARGEMENT D'UN FICHIER DATA EN ENTREE
	def loadDataFile(self, filename):
		dataFile                = open(filename+'.data', "r")
		self.dataFilename       = filename
		
		self.FD_Stokes          = dataFile.readline().replace ( "\n", "" )
		self.FD_Element         = dataFile.readline().replace ( "\n", "" )
		self.FD_Gravity         = dataFile.readline().replace ( "\n", "" )
		self.FD_Convection      = dataFile.readline().replace ( "\n", "" )
		self.FD_Viscoel         = dataFile.readline().replace ( "\n", "" )
		self.FD_Viscoel_Model   = dataFile.readline().replace ( "\n", "" )
		self.FD_Viscoel_Form    = dataFile.readline().replace ( "\n", "" )
		self.FD_Centrifugal     = dataFile.readline().replace ( "\n", "" )
		self.FD_Coriolis        = dataFile.readline().replace ( "\n", "" )
		self.FD_CapForce        = dataFile.readline().replace ( "\n", "" )
		self.FD_Lorentz         = dataFile.readline().replace ( "\n", "" )
		self.FD_External        = dataFile.readline().replace ( "\n", "" )
		self.A1                 = dataFile.readline().replace ( "\n", "" )
		self.A2                 = dataFile.readline().replace ( "\n", "" )
		self.A3                 = dataFile.readline().replace ( "\n", "" )
		self.A4                 = dataFile.readline().replace ( "\n", "" )
		self.A5                 = dataFile.readline().replace ( "\n", "" )
		self.A6                 = dataFile.readline().replace ( "\n", "" )
		self.A7                 = dataFile.readline().replace ( "\n", "" )
		self.A8                 = dataFile.readline().replace ( "\n", "" )
		self.A9                 = dataFile.readline().replace ( "\n", "" )
		self.A10                = dataFile.readline().replace ( "\n", "" )
		self.A11                = dataFile.readline().replace ( "\n", "" )
		self.A12                = dataFile.readline().replace ( "\n", "" )
		self.OptVar1            = dataFile.readline().replace ( "\n", "" )
		self.OptVar2            = dataFile.readline().replace ( "\n", "" )
		self.OptVar3            = dataFile.readline().replace ( "\n", "" )
		self.OptVar4            = dataFile.readline().replace ( "\n", "" )
		self.OptVar5            = dataFile.readline().replace ( "\n", "" )
		self.OptVar6            = dataFile.readline().replace ( "\n", "" )
		self.OptVar7            = dataFile.readline().replace ( "\n", "" )
		self.OptVar8            = dataFile.readline().replace ( "\n", "" )
		self.OptVar9            = dataFile.readline().replace ( "\n", "" )
		self.OptVar10           = dataFile.readline().replace ( "\n", "" )
		
		self.HT_Heat            = dataFile.readline().replace ( "\n", "" )
		self.HT_Element         = dataFile.readline().replace ( "\n", "" )
		self.HT_Convection      = dataFile.readline().replace ( "\n", "" )
		self.HT_ViscDiss        = dataFile.readline().replace ( "\n", "" )
		self.HT_Joule           = dataFile.readline().replace ( "\n", "" )
		self.HT_External        = dataFile.readline().replace ( "\n", "" )
		self.A13                = dataFile.readline().replace ( "\n", "" )
		self.A14                = dataFile.readline().replace ( "\n", "" )
		self.A15                = dataFile.readline().replace ( "\n", "" )
		self.A16                = dataFile.readline().replace ( "\n", "" )
		self.A17                = dataFile.readline().replace ( "\n", "" )
		self.A18                = dataFile.readline().replace ( "\n", "" )
		self.A19                = dataFile.readline().replace ( "\n", "" )
		self.OptVar11           = dataFile.readline().replace ( "\n", "" )
		self.OptVar12           = dataFile.readline().replace ( "\n", "" )
		self.OptVar13           = dataFile.readline().replace ( "\n", "" )

		self.TR_Transport       = dataFile.readline().replace ( "\n", "" )
		self.TR_Element         = dataFile.readline().replace ( "\n", "" )
		self.TR_External        = dataFile.readline().replace ( "\n", "" )
		self.TR_SUPG            = dataFile.readline().replace ( "\n", "" )
		self.TR_DG              = dataFile.readline().replace ( "\n", "" )
		self.TR_DG_SL           = dataFile.readline().replace ( "\n", "" )
		self.TR_DG_SL_Type      = dataFile.readline().replace ( "\n", "" )
		self.TR_eps             = dataFile.readline().replace ( "\n", "" )
		self.TR_DIFFTOL         = dataFile.readline().replace ( "\n", "" )
		self.TR_Recovery        = dataFile.readline().replace ( "\n", "" )
		self.TR_NbFluid         = dataFile.readline().replace ( "\n", "" )
		self.A20                = dataFile.readline().replace ( "\n", "" )
		self.A21                = dataFile.readline().replace ( "\n", "" )
		self.A22                = dataFile.readline().replace ( "\n", "" )
		self.OptVar14           = dataFile.readline().replace ( "\n", "" )
		self.OptVar15           = dataFile.readline().replace ( "\n", "" )
		self.OptVar16           = dataFile.readline().replace ( "\n", "" )
		self.OptVar17           = dataFile.readline().replace ( "\n", "" )
		
		self.EM_Maxwell         = dataFile.readline().replace ( "\n", "" )
		self.EM_Element         = dataFile.readline().replace ( "\n", "" )
		self.EM_Ohm             = dataFile.readline().replace ( "\n", "" )
		self.EM_External        = dataFile.readline().replace ( "\n", "" )
		self.EM_Mixte           = dataFile.readline().replace ( "\n", "" )
		self.EM_Regularisee     = dataFile.readline().replace ( "\n", "" )
		self.EM_eps             = dataFile.readline().replace ( "\n", "" )
		self.A23                = dataFile.readline().replace ( "\n", "" )
		self.A24                = dataFile.readline().replace ( "\n", "" )
		self.A25                = dataFile.readline().replace ( "\n", "" )
		self.A26                = dataFile.readline().replace ( "\n", "" )
		self.A27                = dataFile.readline().replace ( "\n", "" )
		self.OptVar18           = dataFile.readline().replace ( "\n", "" )
		self.OptVar19           = dataFile.readline().replace ( "\n", "" )
		self.OptVar20           = dataFile.readline().replace ( "\n", "" )
		self.OptVar21           = dataFile.readline().replace ( "\n", "" )
		self.OptVar22           = dataFile.readline().replace ( "\n", "" )
		self.OptVar23           = dataFile.readline().replace ( "\n", "" )
		
		self.Turbulence         = dataFile.readline().replace ( "\n", "" )
		self.TurbulenceModel    = dataFile.readline().replace ( "\n", "" )
		self.TurbulenceCS       = dataFile.readline().replace ( "\n", "" )
		self.TurbulenceDelta    = dataFile.readline().replace ( "\n", "" )
		
		self.Unsteady           = dataFile.readline().replace ( "\n", "" )
		self.TimeScheme         = dataFile.readline().replace ( "\n", "" )
		self.maxTimeStep        = dataFile.readline().replace ( "\n", "" )
		self.order              = dataFile.readline().replace ( "\n", "" )
		self.adapt              = dataFile.readline().replace ( "\n", "" )
		self.dt                 = dataFile.readline().replace ( "\n", "" )
		self.dtMin              = dataFile.readline().replace ( "\n", "" )
		self.dtRtol             = dataFile.readline().replace ( "\n", "" )
		self.dtAtol             = dataFile.readline().replace ( "\n", "" )
		
		self.solver             = dataFile.readline().replace ( "\n", "" )
		self.krylov             = dataFile.readline().replace ( "\n", "" )
		self.pkrylov            = dataFile.readline().replace ( "\n", "" )
		self.LPrecond           = dataFile.readline().replace ( "\n", "" )
		self.LPType             = dataFile.readline().replace ( "\n", "" )
		self.RPrecond           = dataFile.readline().replace ( "\n", "" )
		self.RPType             = dataFile.readline().replace ( "\n", "" )
		self.Reordering         = dataFile.readline().replace ( "\n", "" )
		self.Maxfil             = dataFile.readline().replace ( "\n", "" )
		self.maxTol             = dataFile.readline().replace ( "\n", "" )
		self.atol               = dataFile.readline().replace ( "\n", "" )
		
		self.maxPicard          = dataFile.readline().replace ( "\n", "" )
		self.maxNewton          = dataFile.readline().replace ( "\n", "" )
		self.SolTol             = dataFile.readline().replace ( "\n", "" )
		self.ResTol             = dataFile.readline().replace ( "\n", "" )

		self.DGSolTol           = dataFile.readline().replace ( "\n", "" )
		self.DGResTol           = dataFile.readline().replace ( "\n", "" )
		self.DGmaxIter          = dataFile.readline().replace ( "\n", "" )
		
		self.PrecDeg            = dataFile.readline().replace ( "\n", "" )

		self.TR_Masse           = dataFile.readline().replace ( "\n", "" )
		self.A28                = dataFile.readline().replace ( "\n", "" )

		self.FD_Boussinesq      = dataFile.readline().replace ( "\n", "" )
		self.FD_BoussRefTemp    = dataFile.readline().replace ( "\n", "" )
		self.A29                = dataFile.readline().replace ( "\n", "" )
		self.A30                = dataFile.readline().replace ( "\n", "" )
		self.A31                = dataFile.readline().replace ( "\n", "" )
		self.A32                = dataFile.readline().replace ( "\n", "" )
		self.A33                = dataFile.readline().replace ( "\n", "" )
		self.A34                = dataFile.readline().replace ( "\n", "" )
		self.A35                = dataFile.readline().replace ( "\n", "" )
		self.FD_Viscoel         = dataFile.readline().replace ( "\n", "" )
		self.VE_SUPG            = dataFile.readline().replace ( "\n", "" )
		self.VE_DG              = dataFile.readline().replace ( "\n", "" )
		self.VE_alpha           = dataFile.readline().replace ( "\n", "" )
		self.OptVar24           = dataFile.readline().replace ( "\n", "" )
		self.OptVar25           = dataFile.readline().replace ( "\n", "" )
		self.PM_Darcy           = dataFile.readline().replace ( "\n", "" )
		self.PM_External        = dataFile.readline().replace ( "\n", "" )
		self.PM_Element         = dataFile.readline().replace ( "\n", "" )
		self.A36                = dataFile.readline().replace ( "\n", "" )
		self.A37                = dataFile.readline().replace ( "\n", "" )
		self.A38                = dataFile.readline().replace ( "\n", "" )
		self.A39                = dataFile.readline().replace ( "\n", "" )
		self.A40                = dataFile.readline().replace ( "\n", "" )
		self.VE_BETA            = dataFile.readline().replace ( "\n", "" )
		self.VE_STABH           = dataFile.readline().replace ( "\n", "" )
		self.VE_Element         = dataFile.readline().replace ( "\n", "" )
		self.VE_DVESS           = dataFile.readline().replace ( "\n", "" )
		self.A41                = dataFile.readline().replace ( "\n", "" )
		self.EM_DG              = dataFile.readline().replace ( "\n", "" )
		self.A42                = dataFile.readline().replace ( "\n", "" )
		self.A43                = dataFile.readline().replace ( "\n", "" )
		self.A44                = dataFile.readline().replace ( "\n", "" )
		self.A45                = dataFile.readline().replace ( "\n", "" )
		self.EM_ElementDG       = dataFile.readline().replace ( "\n", "" )

# IMPRESSION DU FICHIER DATA
	def printDataFile(self):
		if(self.dataFilename == ''):
			self.dataFilename = 'default'
		dataFile = open(self.dataFilename+'.data', "w")
		
		dataFile.write(self.FD_Stokes.strip().upper()+'\n')
		dataFile.write(self.FD_Element.strip().upper()+'\n')
		dataFile.write(self.FD_Gravity.strip().upper()+'\n')
		dataFile.write(self.FD_Convection.strip().upper()+'\n')
		dataFile.write(self.FD_Viscoel.strip().upper()+'\n')
		dataFile.write(self.FD_Viscoel_Model.strip().upper()+'\n')
		dataFile.write(self.FD_Viscoel_Form.strip().upper()+'\n')
		dataFile.write(self.FD_Centrifugal.strip().upper()+'\n')
		dataFile.write(self.FD_Coriolis.strip().upper()+'\n')
		dataFile.write(self.FD_CapForce.strip().upper()+'\n')
		dataFile.write(self.FD_Lorentz.strip().upper()+'\n')
		dataFile.write(self.FD_External.strip().upper()+'\n')
		dataFile.write(self.A1.strip().upper()+'\n')
		dataFile.write(self.A2.strip().upper()+'\n')
		dataFile.write(self.A3.strip().upper()+'\n')
		dataFile.write(self.A4.strip().upper()+'\n')
		dataFile.write(self.A5.strip().upper()+'\n')
		dataFile.write(self.A6.strip().upper()+'\n')
		dataFile.write(self.A7.strip().upper()+'\n')
		dataFile.write(self.A8.strip().upper()+'\n')
		dataFile.write(self.A9.strip().upper()+'\n')
		dataFile.write(self.A10.strip().upper()+'\n')
		dataFile.write(self.A11.strip().upper()+'\n')
		dataFile.write(self.A12.strip().upper()+'\n')
		dataFile.write(self.OptVar1.strip().upper()+'\n')
		dataFile.write(self.OptVar2.strip().upper()+'\n')
		dataFile.write(self.OptVar3.strip().upper()+'\n')
		dataFile.write(self.OptVar4.strip().upper()+'\n')
		dataFile.write(self.OptVar5.strip().upper()+'\n')
		dataFile.write(self.OptVar6.strip().upper()+'\n')
		dataFile.write(self.OptVar7.strip().upper()+'\n')
		dataFile.write(self.OptVar8.strip().upper()+'\n')
		dataFile.write(self.OptVar9.strip().upper()+'\n')
		dataFile.write(self.OptVar10.strip().upper()+'\n')
		
		dataFile.write(self.HT_Heat.strip().upper()+'\n')
		dataFile.write(self.HT_Element.strip().upper()+'\n')
		dataFile.write(self.HT_Convection.strip().upper()+'\n')
		dataFile.write(self.HT_ViscDiss.strip().upper()+'\n')
		dataFile.write(self.HT_Joule.strip().upper()+'\n')
		dataFile.write(self.HT_External.strip().upper()+'\n')
		dataFile.write(self.A13.strip().upper()+'\n')
		dataFile.write(self.A14.strip().upper()+'\n')
		dataFile.write(self.A15.strip().upper()+'\n')
		dataFile.write(self.A16.strip().upper()+'\n')
		dataFile.write(self.A17.strip().upper()+'\n')
		dataFile.write(self.A18.strip().upper()+'\n')
		dataFile.write(self.A19.strip().upper()+'\n')
		dataFile.write(self.OptVar11.strip().upper()+'\n')
		dataFile.write(self.OptVar12.strip().upper()+'\n')
		dataFile.write(self.OptVar13.strip().upper()+'\n')

		dataFile.write(self.TR_Transport.strip().upper()+'\n')
		dataFile.write(self.TR_Element.strip().upper()+'\n')
		dataFile.write(self.TR_External.strip().upper()+'\n')
		dataFile.write(self.TR_SUPG.strip().upper()+'\n')
		dataFile.write(self.TR_DG.strip().upper()+'\n')
		dataFile.write(self.TR_DG_SL.strip().upper()+'\n')
		dataFile.write(self.TR_DG_SL_Type.strip().upper()+'\n')
		dataFile.write(self.TR_eps.strip().upper()+'\n')
		dataFile.write(self.TR_DIFFTOL.strip().upper()+'\n')
		dataFile.write(self.TR_Recovery.strip().upper()+'\n')
		dataFile.write(self.TR_NbFluid.strip().upper()+'\n')
		dataFile.write(self.A20.strip().upper()+'\n')
		dataFile.write(self.A21.strip().upper()+'\n')
		dataFile.write(self.A22.strip().upper()+'\n')
		dataFile.write(self.OptVar14.strip().upper()+'\n')
		dataFile.write(self.OptVar15.strip().upper()+'\n')
		dataFile.write(self.OptVar16.strip().upper()+'\n')
		dataFile.write(self.OptVar17.strip().upper()+'\n')
		
		dataFile.write(self.EM_Maxwell.strip().upper()+'\n')
		dataFile.write(self.EM_Element.strip().upper()+'\n')
		dataFile.write(self.EM_Ohm.strip().upper()+'\n')
		dataFile.write(self.EM_External.strip().upper()+'\n')
		dataFile.write(self.EM_Mixte.strip().upper()+'\n')
		dataFile.write(self.EM_Regularisee.strip().upper()+'\n')
		dataFile.write(self.EM_eps.strip().upper()+'\n')
		dataFile.write(self.A23.strip().upper()+'\n')
		dataFile.write(self.A24.strip().upper()+'\n')
		dataFile.write(self.A25.strip().upper()+'\n')
		dataFile.write(self.A26.strip().upper()+'\n')
		dataFile.write(self.A27.strip().upper()+'\n')
		dataFile.write(self.OptVar18.strip().upper()+'\n')
		dataFile.write(self.OptVar19.strip().upper()+'\n')
		dataFile.write(self.OptVar20.strip().upper()+'\n')
		dataFile.write(self.OptVar21.strip().upper()+'\n')
		dataFile.write(self.OptVar22.strip().upper()+'\n')
		dataFile.write(self.OptVar23.strip().upper()+'\n')
		
		dataFile.write(self.Turbulence.strip().upper()+'\n')
		dataFile.write(self.TurbulenceModel.strip().upper()+'\n')
		dataFile.write(self.TurbulenceCS.strip().upper()+'\n')
		dataFile.write(self.TurbulenceDelta.strip().upper()+'\n')
		
		dataFile.write(self.Unsteady.strip().upper()+'\n')
		dataFile.write(self.TimeScheme.strip().upper()+'\n')
		dataFile.write(self.maxTimeStep.strip().upper()+'\n')
		dataFile.write(self.order.strip().upper()+'\n')
		dataFile.write(self.adapt.strip().upper()+'\n')
		dataFile.write(self.dt.strip().upper()+'\n')
		dataFile.write(self.dtMin.strip().upper()+'\n')
		dataFile.write(self.dtRtol.strip().upper()+'\n')
		dataFile.write(self.dtAtol.strip().upper()+'\n')
		
		dataFile.write(self.solver.strip().upper()+'\n')
		dataFile.write(self.krylov.strip().upper()+'\n')
		dataFile.write(self.pkrylov.strip().upper()+'\n')
		dataFile.write(self.LPrecond.strip().upper()+'\n')
		dataFile.write(self.LPType.strip().upper()+'\n')
		dataFile.write(self.RPrecond.strip().upper()+'\n')
		dataFile.write(self.RPType.strip().upper()+'\n')
		dataFile.write(self.Reordering.strip().upper()+'\n')
		dataFile.write(self.Maxfil.strip().upper()+'\n')
		dataFile.write(self.maxTol.strip().upper()+'\n')
		dataFile.write(self.atol.strip().upper()+'\n')
		
		dataFile.write(self.maxPicard.strip().upper()+'\n')
		dataFile.write(self.maxNewton.strip().upper()+'\n')
		dataFile.write(self.SolTol.strip().upper()+'\n')
		dataFile.write(self.ResTol.strip().upper()+'\n')

		dataFile.write(self.DGSolTol.strip().upper()+'\n')
		dataFile.write(self.DGResTol.strip().upper()+'\n')
		dataFile.write(self.DGmaxIter.strip().upper()+'\n')
		
		dataFile.write(self.PrecDeg.strip().upper()+'\n')

		dataFile.write(self.TR_Masse.strip().upper()+'\n')
		dataFile.write(self.A28.strip().upper()+'\n')

		dataFile.write(self.FD_Boussinesq.strip().upper()+'\n')
		dataFile.write(self.FD_BoussRefTemp.strip().upper()+'\n')
		dataFile.write(self.A29.strip().upper()+'\n')
		dataFile.write(self.A30.strip().upper()+'\n')
		dataFile.write(self.A31.strip().upper()+'\n')
		dataFile.write(self.A32.strip().upper()+'\n')
		dataFile.write(self.A33.strip().upper()+'\n')
		dataFile.write(self.A34.strip().upper()+'\n')
		dataFile.write(self.A35.strip().upper()+'\n')
		dataFile.write(self.FD_Viscoel.strip().upper()+'\n')
		dataFile.write(self.VE_SUPG.strip().upper()+'\n')
		dataFile.write(self.VE_DG.strip().upper()+'\n')
		dataFile.write(self.VE_alpha.strip().upper()+'\n')
		dataFile.write(self.OptVar24.strip().upper()+'\n')
		dataFile.write(self.OptVar25.strip().upper()+'\n')
		dataFile.write(self.PM_Darcy.strip().upper()+'\n')
		dataFile.write(self.PM_External.strip().upper()+'\n')
		dataFile.write(self.PM_Element.strip().upper()+'\n')
		dataFile.write(self.A36.strip().upper()+'\n')
		dataFile.write(self.A37.strip().upper()+'\n')
		dataFile.write(self.A38.strip().upper()+'\n')
		dataFile.write(self.A39.strip().upper()+'\n')
		dataFile.write(self.A40.strip().upper()+'\n')
		dataFile.write(self.VE_BETA.strip().upper()+'\n')
		dataFile.write(self.VE_STABH.strip().upper()+'\n')
		dataFile.write(self.VE_Element.strip().upper()+'\n')
		dataFile.write(self.VE_DVESS.strip().upper()+'\n')
		dataFile.write(self.A41.strip().upper()+'\n')
		dataFile.write(self.EM_DG.strip().upper()+'\n')
		dataFile.write(self.A42.strip().upper()+'\n')
		dataFile.write(self.A43.strip().upper()+'\n')
		dataFile.write(self.A44.strip().upper()+'\n')
		dataFile.write(self.A45.strip().upper()+'\n')
		dataFile.write(self.EM_ElementDG.strip().upper()+'\n')

		dataFile.close()
			
# IMPRESSION D'UN FICHIER DATA AVEC LES OPTIONS PAR DEFAUT
	def printDefault(self):
		self.initDataFile()
		self.printDataFile()
		
#======================================================================#
	def EquatioFD_Settings(self):
		
		equationsTitle=urwid.Text( [('title',"EQUATIONS")])
# DYNAMIQUE DES FLUIDES
		self.FD_Stokes_CheckBox=urwid.CheckBox("Stokes", self.FD_Stokes.upper()=='.TRUE.', False, on_state_change=self.set_FD_Stokes_event)
		self.FD_Stokes_CheckBox=urwid.AttrWrap(self.FD_Stokes_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Convection_CheckBox=urwid.CheckBox("   Convection", self.FD_Convection.upper()=='.TRUE.', False, on_state_change=self.set_FD_Convection_event)
		self.FD_Convection_CheckBox=urwid.AttrWrap(self.FD_Convection_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Viscoel_CheckBox=urwid.CheckBox("   Viscoelasticite (deg(U)==2)", self.FD_Viscoel.upper()=='.TRUE.', False, on_state_change=self.set_FD_Viscoel_event)
		self.FD_Viscoel_CheckBox=urwid.AttrWrap(self.FD_Viscoel_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Gravity_CheckBox=urwid.CheckBox("   Gravite", self.FD_Gravity.upper()=='.TRUE.', False, on_state_change=self.set_FD_Gravity_event)
		self.FD_Gravity_CheckBox=urwid.AttrWrap(self.FD_Gravity_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Boussinesq_CheckBox=urwid.CheckBox("      Boussinesq", self.FD_Boussinesq.upper()=='.TRUE.', False, on_state_change=self.set_FD_Boussinesq_event)
		self.FD_Boussinesq_CheckBox=urwid.AttrWrap(self.FD_Boussinesq_CheckBox, 'checkbox', 'checkbox')

		self.FD_Centrifugal_CheckBox=urwid.CheckBox("   Force centrifuge", self.FD_Centrifugal.upper()=='.TRUE.', False, on_state_change=self.set_FD_Centrifugal_event)
		self.FD_Centrifugal_CheckBox=urwid.AttrWrap(self.FD_Centrifugal_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Coriolis_CheckBox=urwid.CheckBox("   Force de Coriolis", self.FD_Coriolis.upper()=='.TRUE.', False, on_state_change=self.set_FD_Coriolis_event)
		self.FD_Coriolis_CheckBox=urwid.AttrWrap(self.FD_Coriolis_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_CapForce_CheckBox=urwid.CheckBox("   Force capillaire", self.FD_CapForce.upper()=='.TRUE.', False, on_state_change=self.set_FD_CapForce_event)
                self.FD_CapForce_CheckBox=urwid.AttrWrap(self.FD_CapForce_CheckBox, 'checkbox', 'checkbox')
                
                self.FD_Lorentz_CheckBox=urwid.CheckBox("   Force de Lorentz", self.FD_Lorentz.upper()=='.TRUE.', False, on_state_change=self.set_FD_Lorentz_event)
		self.FD_Lorentz_CheckBox=urwid.AttrWrap(self.FD_Lorentz_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_External_CheckBox=urwid.CheckBox("   Force externe", self.FD_External.upper()=='.TRUE.', False, on_state_change=self.set_FD_External_event)
		self.FD_External_CheckBox=urwid.AttrWrap(self.FD_External_CheckBox, 'checkbox', 'checkbox')
		
		self.FD_Viscoel_CheckBox=urwid.CheckBox("   Viscoelastique", self.FD_Viscoel.upper()=='.TRUE.', False, on_state_change=self.set_FD_Viscoel_event)
		self.FD_Viscoel_CheckBox=urwid.AttrWrap(self.FD_Viscoel_CheckBox, 'checkbox', 'checkbox')
		
		pile1 = urwid.Pile([
		self.FD_Stokes_CheckBox, 
		self.FD_Convection_CheckBox, 
		#self.FD_Viscoel_CheckBox, 
		self.FD_Gravity_CheckBox,
		self.FD_Boussinesq_CheckBox, 
		self.FD_Centrifugal_CheckBox, 
		self.FD_Coriolis_CheckBox, 
		self.FD_CapForce_CheckBox, 
		self.FD_Lorentz_CheckBox, 
		self.FD_External_CheckBox, 
		self.FD_Viscoel_CheckBox],
		focus_item=0)
		
# EQUATION DE LA CHALEUR
		self.HT_EquatioFD_CheckBox=urwid.CheckBox("Chaleur / Energie", self.HT_Heat.upper()=='.TRUE.', False, on_state_change=self.set_HT_EquatioFD_event)
		self.HT_EquatioFD_CheckBox=urwid.AttrWrap(self.HT_EquatioFD_CheckBox, 'checkbox', 'checkbox')
		
		self.HT_Convection_CheckBox=urwid.CheckBox("   Convection", self.HT_Convection.upper()=='.TRUE.', False, on_state_change=self.set_HT_Convection_event)
		self.HT_Convection_CheckBox=urwid.AttrWrap(self.HT_Convection_CheckBox, 'checkbox', 'checkbox')
		
		self.HT_ViscDiss_CheckBox=urwid.CheckBox("   Dissipation visqueuse", self.HT_ViscDiss.upper()=='.TRUE.', False, on_state_change=self.set_HT_ViscDiss_event)
		self.HT_ViscDiss_CheckBox=urwid.AttrWrap(self.HT_ViscDiss_CheckBox, 'checkbox', 'checkbox')
		
		self.HT_Joule_CheckBox=urwid.CheckBox("   Effet Joule", self.HT_Joule.upper()=='.TRUE.', False, on_state_change=self.set_HT_Joule_event)
		self.HT_Joule_CheckBox=urwid.AttrWrap(self.HT_Joule_CheckBox, 'checkbox', 'checkbox')
		
		self.HT_External_CheckBox=urwid.CheckBox("   Force externe", self.HT_External.upper()=='.TRUE.', False, on_state_change=self.set_HT_External_event)
		self.HT_External_CheckBox=urwid.AttrWrap(self.HT_External_CheckBox, 'checkbox', 'checkbox')
		
		pile2 = urwid.Pile([
		self.HT_EquatioFD_CheckBox, 
		self.HT_Convection_CheckBox, 
		self.HT_ViscDiss_CheckBox, 
		self.HT_Joule_CheckBox, 
		self.HT_External_CheckBox],
		focus_item=0)
		
		
# EQUATION DE TRANSPORT
		self.TR_EquatioFD_CheckBox=urwid.CheckBox("Transport / Hyperbolique", self.TR_Transport.upper()=='.TRUE.', False, on_state_change=self.set_TR_EquatioFD_event)
		self.TR_EquatioFD_CheckBox=urwid.AttrWrap(self.TR_EquatioFD_CheckBox, 'checkbox', 'checkbox')
		
		self.TR_External_CheckBox=urwid.CheckBox("   Force externe", self.TR_External.upper()=='.TRUE.', False, on_state_change=self.set_TR_External_event)
		self.TR_External_CheckBox=urwid.AttrWrap(self.TR_External_CheckBox, 'checkbox', 'checkbox')
		
		self.TR_Masse_CheckBox=urwid.CheckBox("   Masse", self.TR_Masse.upper()=='.TRUE.', False, on_state_change=self.set_TR_Masse_event)
		self.TR_Masse_CheckBox=urwid.AttrWrap(self.TR_Masse_CheckBox, 'checkbox', 'checkbox')
		
		pile3 = urwid.Pile([
		self.TR_EquatioFD_CheckBox, 
		self.TR_External_CheckBox,
		self.TR_Masse_CheckBox],
		focus_item=0)
		
# EQUATION DE MAXWELL
		self.EM_EquatioFD_CheckBox=urwid.CheckBox("Maxwell", self.EM_Maxwell  .upper()=='.TRUE.', False, on_state_change=self.set_EM_EquatioFD_event)
		self.EM_EquatioFD_CheckBox=urwid.AttrWrap(self.EM_EquatioFD_CheckBox, 'checkbox', 'checkbox')
		
		self.EM_Ohm_CheckBox=urwid.CheckBox("   Force de Ohm", self.EM_Ohm.upper()=='.TRUE.', False, on_state_change=self.set_EM_Ohm_event)
		self.EM_Ohm_CheckBox=urwid.AttrWrap(self.EM_Ohm_CheckBox, 'checkbox', 'checkbox')
		
		self.EM_External_CheckBox=urwid.CheckBox("   Force externe", self.EM_External.upper()=='.TRUE.', False, on_state_change=self.set_EM_External_event)
		self.EM_External_CheckBox=urwid.AttrWrap(self.EM_External_CheckBox, 'checkbox', 'checkbox')
		
		pile4 = urwid.Pile([
		self.EM_EquatioFD_CheckBox, 
		self.EM_Ohm_CheckBox, 
		self.EM_External_CheckBox,],
		focus_item=0)

# EQUATION DES MILIEUX POREUX
		self.PM_Darcy_CheckBox=urwid.CheckBox("Darcy", self.PM_Darcy.upper()=='.TRUE.', False, on_state_change=self.set_PM_Darcy_event)
		self.PM_Darcy_CheckBox=urwid.AttrWrap(self.PM_Darcy_CheckBox, 'checkbox', 'checkbox')
		
		self.PM_External_CheckBox=urwid.CheckBox("   Force externe", self.PM_External.upper()=='.TRUE.', False, on_state_change=self.set_PM_External_event)
		self.PM_External_CheckBox=urwid.AttrWrap(self.PM_External_CheckBox, 'checkbox', 'checkbox')
		
		pile5 = urwid.Pile([
		self.PM_Darcy_CheckBox,
		self.PM_External_CheckBox,],
		focus_item=0)
		
		output = urwid.Columns([pile1, pile2, pile3, pile4, pile5], 0, focus_column=0)
		return output
		
		
# LES EVENEMENTS POUR LES EQUATIONS
	def set_FD_Stokes_event(self, rb, state):
		if state:
			self.FD_Stokes = '.TRUE.'
		else:
			self.FD_Stokes = '.FALSE.'
			
	def set_FD_Convection_event(self, rb, state):
		if state:
			self.FD_Convection = '.TRUE.'
		else:
			self.FD_Convection = '.FALSE.'
			
	def set_FD_Viscoel_event(self, rb, state):
		if state:
			self.FD_Viscoel = '.TRUE.'
		else:
			self.FD_Viscoel = '.FALSE.'
			
	def set_FD_Gravity_event(self, rb, state):
		if state:
			self.FD_Gravity = '.TRUE.'
		else:
			self.FD_Gravity = '.FALSE.'
	
	def set_FD_Boussinesq_event(self, rb, state):
		if state:
			self.FD_Boussinesq = '.TRUE.'
		else:
			self.FD_Boussinesq = '.FALSE.'		
	
	def set_FD_Centrifugal_event(self, rb, state):
		if state:
			self.FD_Centrifugal = '.TRUE.'	
		else:
			self.FD_Centrifugal = '.FALSE.'	
			
	def set_FD_Coriolis_event(self, rb, state):
		if state:
			self.FD_Coriolis = '.TRUE.'
		else:
			self.FD_Coriolis = '.FALSE.'
			
	def set_FD_CapForce_event(self, rb, state):
		if state:
			self.FD_CapForce = '.TRUE.'
		else:
			self.FD_CapForce = '.FALSE.'
			
	def set_FD_Lorentz_event(self, rb, state):
		if state:
			self.FD_Lorentz = '.TRUE.'
		else:
			self.FD_Lorentz = '.FALSE.'
			
	def set_FD_External_event(self, rb, state):
		if state:
			self.FD_External = '.TRUE.'
		else:
			self.FD_External = '.FALSE.'
			
	def set_FD_Viscoel_event(self, rb, state):
		if state:
			self.FD_Viscoel = '.TRUE.'
		else:
			self.FD_Viscoel = '.FALSE.'
			
	
				
	def set_HT_EquatioFD_event(self, rb, state):
		if state:
			self.HT_Heat = '.TRUE.'
		else:
			self.HT_Heat = '.FALSE.'
			
	def set_HT_Convection_event(self, rb, state):
		if state:
			self.HT_Convection = '.TRUE.'
		else:
			self.HT_Convection = '.FALSE.'
			
	def set_HT_ViscDiss_event(self, rb, state):
		if state:
			self.HT_ViscDiss = '.TRUE.'
		else:
			self.HT_ViscDiss = '.FALSE.'
			
	def set_HT_Joule_event(self, rb, state):
		if state:
			self.HT_Joule = '.TRUE.'	
		else:
			self.HT_Joule = '.FALSE.'
			
	def set_HT_External_event(self, rb, state):
		if state:
			self.HT_External = '.TRUE.'
		else:
			self.HT_External = '.FALSE.'
			
	
	
	def set_TR_EquatioFD_event(self, rb, state):
		if state:
			self.TR_Transport = '.TRUE.'	
		else:
			self.TR_Transport = '.FALSE.'
			
	def set_TR_External_event(self, rb, state):
		if state:
			self.TR_External = '.TRUE.'
		else:
			self.TR_External = '.FALSE.'
			
	def set_TR_Masse_event(self, rb, state):
		if state:
			self.TR_Masse = '.TRUE.'
		else:
			self.TR_Masse = '.FALSE.'
			
			
		
	def set_EM_EquatioFD_event(self, rb, state):
		if state:
			self.EM_Maxwell   = '.TRUE.'
		else:
			self.EM_Maxwell   = '.FALSE.'
			
	def set_EM_Ohm_event(self, rb, state):
		if state:
			self.EM_Ohm = '.TRUE.'	
		else:
			self.EM_Ohm = '.FALSE.'
			
	def set_EM_External_event(self, rb, state):
		if state:
			self.EM_External = '.TRUE.'
		else:
			self.EM_External = '.FALSE.'

	def set_PM_Darcy_event(self, rb, state):
		if state:
			self.PM_Darcy = '.TRUE.'
		else:
			self.PM_Darcy = '.FALSE.'
			
	def set_PM_External_event(self, rb, state):
		if state:
			self.PM_External = '.TRUE.'
		else:
			self.PM_External = '.FALSE.'
			
#======================================================================#
	def Elements_Settings(self):
		NSEL=[];
		VIEL=[];
		HTEL=[];
		TREL=[];
		EMEL=[];
		PMEL=[];
		VEEL=[];
		EMEL1=[];
		
# EQUATIONS DE NAVIER-STOKES
		elementTitle=urwid.Text( [('title',"ELEMENTS")])
		StokesElementTitle=urwid.Text( [('warning',"   U-P")])
		self.FD_Element1 = self.create_radio_button(NSEL, 'P2+P1', self.FD_Element=='P2+P1', self.FD_element_event)
		self.FD_Element2 = self.create_radio_button(NSEL, 'P2P1', self.FD_Element=='P2P1', self.FD_element_event)
		self.FD_Element3 = self.create_radio_button(NSEL, 'P1+P0', self.FD_Element=='P1+P0', self.FD_element_event)
		self.FD_Element4 = self.create_radio_button(NSEL, 'MINI', self.FD_Element=='MINI', self.FD_element_event)
		ViscoelElementTitle=urwid.Text( [('warning',"  deg(Tau) <= deg(U)")])
		TiretTitle=urwid.Text( [('subtitle',"   -")])
		self.VE_Element1 = self.create_radio_button(VEEL, 'P1', self.VE_Element=='P1', self.VE_element_event)
		self.VE_Element2 = self.create_radio_button(VEEL, 'P2', self.VE_Element=='P2', self.VE_element_event)
		
		pile1 = urwid.Pile([
		StokesElementTitle,
		self.FD_Element4, 
		self.FD_Element3, 
		self.FD_Element2, 
		self.FD_Element1,
		ViscoelElementTitle,
		self.VE_Element1,
		self.VE_Element2],
		focus_item=1)
		
		
# EQUATION DE LA CHALEUR 
		HT_Element_Warning=urwid.Text( [('warning',"deg(T) <= deg(U)")])
		self.HT_Element1 = self.create_radio_button(HTEL, 'P2', self.HT_Element=='P2', self.HT_element_event)
		self.HT_Element2 = self.create_radio_button(HTEL, 'P1', self.HT_Element=='P1', self.HT_element_event)
		
		pile2 = urwid.Pile([
		HT_Element_Warning, 
		self.HT_Element2, 
		self.HT_Element1],
		focus_item=1)
			
# EQUATION DE TRANSPORT 
		TR_Element_Warning=urwid.Text( [('warning',"deg(F) <= deg(U)")])
		TR_Element_Warning1=urwid.Text( [('warning',"ET deg(F) = deg(Tau)")])
		self.TR_Element1 = self.create_radio_button(TREL, 'P2', self.TR_Element=='P2', self.TR_element_event)
		self.TR_Element2 = self.create_radio_button(TREL, 'P1', self.TR_Element=='P1', self.TR_element_event)
		
		pile3 = urwid.Pile([
		TR_Element_Warning, 
		TR_Element_Warning1, 
		self.TR_Element2, 
		self.TR_Element1],
		focus_item=1)
		
# EQUATION DE MAXWELL
		EM_Element_Warning=urwid.Text( [('warning',"   H")])
		self.EM_Element1 = self.create_radio_button(EMEL, 'N1', self.EM_Element=='N1', self.EM_element_event)
		EM_Element_Warning1=urwid.Text( [('warning'," DG : H-E")])
		self.EM_Element2 = self.create_radio_button(EMEL1, 'P1P1', self.EM_ElementDG=='P1P1', self.EM_elementDG_event)
		self.EM_Element3 = self.create_radio_button(EMEL1, 'P2P1', self.EM_ElementDG=='P2P1', self.EM_elementDG_event)
		self.EM_Element4 = self.create_radio_button(EMEL1, 'P1P2', self.EM_ElementDG=='P1P2', self.EM_elementDG_event)
		self.EM_Element5 = self.create_radio_button(EMEL1, 'P2P2', self.EM_ElementDG=='P2P2', self.EM_elementDG_event)
		
		
		pile4 = urwid.Pile([
		EM_Element_Warning,
		self.EM_Element1,
		EM_Element_Warning1,
		self.EM_Element2,
		self.EM_Element3,
		self.EM_Element4,
		self.EM_Element5],
		focus_item=1)

# EQUATION DES MILIEUX POREUX 
		DarcyElementTitle=urwid.Text( [('warning',"   U-P")])
		self.PM_Element1 = self.create_radio_button(PMEL, 'RT1P0', self.PM_Element=='RT1P0', self.PM_element_event)
		
		pile5 = urwid.Pile([
		DarcyElementTitle,
		self.PM_Element1],
		focus_item=1)
		
		output = urwid.Columns([pile1, pile2, pile3, pile4, pile5], 0, focus_column=0)
		return output
		

# LES EVENEMENTS POUR LES ELEMENTS
	def FD_element_event(self, rb, state):
		if state:
			self.FD_Element = rb.get_label()

	def VE_element_event(self, rb, state):
		if state:
			self.VE_Element = rb.get_label()
		
	def HT_element_event(self, rb, state):
		if state:
			self.HT_Element = rb.get_label()
			
	def TR_element_event(self, rb, state):
		if state:
			self.TR_Element = rb.get_label()	
				
	def EM_element_event(self, rb, state):
		if state:
			self.EM_Element   = rb.get_label()

	def PM_element_event(self, rb, state):
		if state:
			self.PM_Element = rb.get_label()
				
	def EM_elementDG_event(self, rb, state):
		if state:
			self.EM_ElementDG   = rb.get_label()	
			
#======================================================================#
# OPTIONS DES EQUATIONS
	def Equations_Options_Settings(self):
# EQUATIONS DE NAVIER-STOKES
		VEMD = []
		VEPT = []
		VEPT1= []
		VEF  = []
		FD_BoussRefTemp = self.create_edit("Approx. de Boussinesq temp. de ref.     : ", self.FD_BoussRefTemp, self.edit_FD_BoussRefTemp_event)
		ViscoElTitle    = urwid.Text( [('warning',"Viscoelasticite")])
		VEStabTitle 	= urwid.Text( [('subtitle',"Stabilisation")])
		self.VE_SUPG_CheckBox=urwid.CheckBox("SUPG", self.VE_SUPG.upper()=='.TRUE.', False, on_state_change=self.set_VE_SUPG_event)
		VEDGTitle 		= urwid.Text( [('subtitle',"Methode DG")])
		self.VE_DG_CheckBox=urwid.CheckBox("DG", self.VE_DG.upper()=='.TRUE.', False, on_state_change=self.set_VE_DG_event)
		VEParamTitle    = urwid.Text( [('subtitle',"Stabilisation Stokes:")])
		self.VE_DVESS_CheckBox=urwid.CheckBox("DVESS", self.VE_DVESS.upper()=='.TRUE.', False, on_state_change=self.set_VE_DVESS_event)
		VE_alpha        = self.create_edit("alpha            : ", self.VE_alpha, self.edit_VE_alpha_event)
		VEParamTitle1    = urwid.Text( [('subtitle',"Stabilisation loi de comportement:")])
		self.VE_STABH_CheckBox=urwid.CheckBox("DCLS", self.VE_STABH.upper()=='.TRUE.', False, on_state_change=self.set_VE_STABH_event)
		VE_BETA         = self.create_edit("beta             : ", self.VE_BETA, self.edit_VE_BETA_event)
		VEModelTitle    = urwid.Text( [('subtitle',"Modele")])
		self.VE_MODEL1  = self.create_radio_button(VEMD, 'MAXWELL', self.FD_Viscoel_Model =='MAXWELL', self.FD_Viscoel_Model_event)
		self.VE_MODEL2  = self.create_radio_button(VEMD, 'OLDROYD-B', self.FD_Viscoel_Model =='OLDROYD-B', self.FD_Viscoel_Model_event)
		self.VE_MODEL3  = self.create_radio_button(VEMD, 'PHAN-TIEN-TANNER', self.FD_Viscoel_Model =='PHAN-TIEN-TANNER', self.FD_Viscoel_Model_event)
		self.VE_MODEL4  = self.create_radio_button(VEMD, 'GIESEKUS', self.FD_Viscoel_Model =='GIESEKUS', self.FD_Viscoel_Model_event)
		VEFormTitle     = urwid.Text( [('subtitle', "Formulation")])
		self.VE_FORM1  = self.create_radio_button(VEF, 'CLASSIQUE', self.FD_Viscoel_Form =='CLASSIQUE', self.FD_Viscoel_Form_event)
		self.VE_FORM2  = self.create_radio_button(VEF, 'LOG-CONFORMATION', self.FD_Viscoel_Form =='LOG-CONFORMATION', self.FD_Viscoel_Form_event)

# EQUATION DE LA CHALEUR

# EQUATION DE TRANSPORT
		TRSUPG   = []
		TRDG     = []
		RECOVERY = []
		TRSL     = []
		StabTitle = urwid.Text( [('subtitle',"Stabilisation")])
		self.TR_SUPG_CheckBox=urwid.CheckBox("SUPG", self.TR_SUPG.upper()=='.TRUE.', False, on_state_change=self.set_TR_SUPG_event)
		DGTitle = urwid.Text( [('subtitle',"Methode DG")])
		self.TR_DG_CheckBox=urwid.CheckBox("DG", self.TR_DG.upper()=='.TRUE.', False, on_state_change=self.set_TR_DG_event)
		self.TR_DG_SL_CheckBox=urwid.CheckBox("Limiteur de pente", self.TR_DG_SL.upper()=='.TRUE.', False, on_state_change=self.set_TR_DG_SL_event)
		self.TR_DG_SL_Type1 = self.create_radio_button(TRSL, 'ZHANG-SHU', self.TR_DG_SL_Type=='ZHANG-SHU', self.TR_DG_SL_Type_event)
		ParamTitle = urwid.Text( [('subtitle',"Parametres")])
		TR_eps     = self.create_edit("eps              : ", self.TR_eps, self.edit_TR_eps_event)
		TR_DIFFTOL = self.create_edit("diffusion tol    : ", self.TR_DIFFTOL, self.edit_TR_DIFFTOL_event)
		TR_NbFluid = self.create_edit("nbFluid (2 ou 3) : ", self.TR_NbFluid, self.edit_TR_NbFluid_event)
		
		TR_Recovery = urwid.Text( [('subtitle',"Reconstruction des derivees")])
                SLF  = self.create_radio_button(RECOVERY, 'SLF', self.TR_Recovery.upper()=='SLF', self.set_TR_Recovery_event)
                DLF  = self.create_radio_button(RECOVERY, 'DLF', self.TR_Recovery.upper()=='DLF', self.set_TR_Recovery_event)
                QF   = self.create_radio_button(RECOVERY, 'QF', self.TR_Recovery.upper()=='QF', self.set_TR_Recovery_event)
		MR   = self.create_radio_button(RECOVERY, 'MR', self.TR_Recovery.upper()=='MR', self.set_TR_Recovery_event)
                DL2P = self.create_radio_button(RECOVERY, 'DL2P', self.TR_Recovery.upper()=='DL2P', self.set_TR_Recovery_event)

# EQUATION DE MAXWELL
		self.EM_Mixte_CheckBox=urwid.CheckBox("Mixte", self.EM_Mixte.upper()=='.TRUE.', False, on_state_change=self.set_EM_Mixte_event)
		self.EM_Mixte_CheckBox=urwid.AttrWrap(self.EM_Mixte_CheckBox, 'checkbox', 'checkbox')
		
		self.EM_Regularisee_CheckBox=urwid.CheckBox("Regularisee", self.EM_Regularisee.upper()=='.TRUE.', False, on_state_change=self.set_EM_Regularisee_event)
		self.EM_Regularisee_CheckBox=urwid.AttrWrap(self.EM_Regularisee_CheckBox, 'checkbox', 'checkbox')
		
		EM_eps = self.create_edit("    eps : ", self.EM_eps, self.edit_EM_eps_event)

		EMDGTitle 		= urwid.Text( [('subtitle',"Formulation relaxee")])
		EMDGTitle1		= urwid.Text( [('subtitle',"Methode DG")])
		self.EM_DG_CheckBox=urwid.CheckBox("DG", self.EM_DG.upper()=='.TRUE.', False, on_state_change=self.set_EM_DG_event)
		
		pile1 = urwid.Pile([FD_BoussRefTemp, BlankTitle, ViscoElTitle,BlankTitle,VEStabTitle,self.VE_SUPG_CheckBox,BlankTitle,VEDGTitle,self.VE_DG_CheckBox,BlankTitle,VEParamTitle, self.VE_DVESS_CheckBox, VE_alpha,BlankTitle, VEParamTitle1, self.VE_STABH_CheckBox, VE_BETA, BlankTitle,VEModelTitle,self.VE_MODEL1,self.VE_MODEL2,self.VE_MODEL3,self.VE_MODEL4,BlankTitle,VEFormTitle,self.VE_FORM1,self.VE_FORM2],focus_item=0)
		pile3 = urwid.Pile([StabTitle, self.TR_SUPG_CheckBox, BlankTitle, DGTitle, self.TR_DG_CheckBox, BlankTitle, self.TR_DG_SL_CheckBox, self.TR_DG_SL_Type1, BlankTitle, ParamTitle, TR_eps, TR_DIFFTOL, TR_NbFluid, BlankTitle, TR_Recovery, SLF, DLF, QF, MR, DL2P], focus_item=4)
		pile4 = urwid.Pile([self.EM_Mixte_CheckBox, BlankTitle, self.EM_Regularisee_CheckBox, EM_eps, BlankTitle, EMDGTitle, EMDGTitle1, self.EM_DG_CheckBox], focus_item=0)
		
# EQUATION DES MILIEUX POREUX 
		output = urwid.Columns([pile1, Blank, pile3, pile4, Blank], 0, focus_column=0)
		return output
		
# GESTION DES EVENEMENTS
	def edit_FD_BoussRefTemp_event(self, w, text):
                self.FD_BoussRefTemp = text

	def set_VE_SUPG_event(self, rb, state):
		if state:
			self.VE_SUPG = '.true.'
		else:
			self.VE_SUPG = '.false.'

	def set_VE_DG_event(self, rb, state):
		if state:
			self.VE_DG = '.true.'
		else:
			self.VE_DG = '.false.'

	def set_VE_STABH_event(self, rb, state):
		if state:
			self.VE_STABH = '.true.'
		else:
			self.VE_STABH = '.false.'

	def set_VE_DVESS_event(self, rb, state):
		if state:
			self.VE_DVESS = '.true.'
		else:
			self.VE_DVESS = '.false.'
			
	def edit_VE_alpha_event(self, w, text):
                self.VE_alpha = text
			
	def edit_VE_BETA_event(self, w, text):
                self.VE_BETA = text

	def FD_Viscoel_Model_event(self, rb, state):
		if state:
			self.FD_Viscoel_Model  = rb.get_label()

	def set_TR_SUPG_event(self, rb, state):
		if state:
			self.TR_SUPG = '.true.'
		else:
			self.TR_SUPG = '.false.'

	def set_TR_DG_event(self, rb, state):
		if state:
			self.TR_DG = '.true.'
		else:
			self.TR_DG = '.false.'

	def set_TR_DG_SL_event(self, rb, state):
		if state:
			self.TR_DG_SL = '.true.'
		else:
			self.TR_DG_SL = '.false.'	
				
	def TR_DG_SL_Type_event(self, rb, state):
		if state:
			self.TR_DG_SL_Type   = rb.get_label()
			
	def edit_TR_eps_event(self, w, text):
                self.TR_eps = text
                
	def edit_TR_NbFluid_event(self, w, text):
                self.TR_NbFluid = text
                
	def edit_TR_DIFFTOL_event(self, w, text):
                self.TR_DIFFTOL = text
                
	def set_TR_Recovery_event(self, rb, state):
                if state:
                        self.TR_Recovery = rb.get_label() 
			
	def set_EM_Mixte_event(self, rb, state):
		if state:
			self.EM_Mixte = '.TRUE.'
		else:
			self.EM_Mixte = '.FALSE.'
			
	def set_EM_Regularisee_event(self, rb, state):
		if state:
			self.EM_Regularisee = '.TRUE.'
		else:
			self.EM_Regularisee = '.FALSE.'
			
	def edit_EM_eps_event(self, w, text):
                self.EM_eps = text

	def FD_Viscoel_Form_event(self, rb, state):
		if state:
			self.FD_Viscoel_Form  = rb.get_label()

	def set_EM_DG_event(self, rb, state):
		if state:
			self.EM_DG = '.true.'
		else:
			self.EM_DG = '.false.'
			
	
			
#======================================================================#			
	def Adimensional_Settings(self):
		adimTitle=urwid.Text( [('title',"ADIMENSIONALISATION")])
# EQUATIONS DE NAVIER-STOKES
		A1  = self.create_edit("rho dU/dt             : ", self.A1, self.edit_A1_event)
		A2  = self.create_edit("rho (U grad)U         : ", self.A2, self.edit_A2_event)
		A3  = self.create_edit("div(mu gamma(U))      : ", self.A3, self.edit_A3_event)
		A4  = self.create_edit("div(mu_T gamma(U))    : ", self.A4, self.edit_A4_event)
		A35 = self.create_edit("div(Tij)              : ", self.A35, self.edit_A35_event)
		A5  = self.create_edit("grad(P)               : ", self.A5, self.edit_A5_event)               
		A6  = self.create_edit("force de gravite      : ", self.A6, self.edit_A6_event)
		A29  = self.create_edit("force de Boussinesq   : ", self.A29, self.edit_A29_event)
		A7  = self.create_edit("force centrifuge      : ", self.A7, self.edit_A7_event)
		A8  = self.create_edit("force de Coriolis     : ", self.A8, self.edit_A8_event)
		A9  = self.create_edit("force capillaire      : ", self.A9, self.edit_A9_event)
		A10 = self.create_edit("force de Lorentz      : ", self.A10, self.edit_A10_event)
		A11 = self.create_edit("force externe         : ", self.A11, self.edit_A11_event)
		A12 = self.create_edit("div(U)                : ", self.A12, self.edit_A12_event)
		A30 = self.create_edit("dTij/dt               : ", self.A30, self.edit_A30_event)
		A31 = self.create_edit("(U grad)Tij           : ", self.A31, self.edit_A31_event)
		A32 = self.create_edit("grad U Tij+Tij grad U : ", self.A32, self.edit_A32_event)
		A33 = self.create_edit("modele Tij            : ", self.A33, self.edit_A33_event)
		A34 = self.create_edit("eta gamma(U)          : ", self.A34, self.edit_A34_event)
		A41 = self.create_edit("modele                : ", self.A41, self.edit_A41_event)
		
		pile1 = urwid.Pile([
		A1, 
		A2, 
		A3, 
		A4, 
		A35,
		A5, 
		A6,
		A29, 
		A7, 
		A8,
		A9, 
		A10, 
		A11,
		A12, 
		A30,
		A31, 
		A32, 
		A33, 
		A41,
		A34],
		focus_item=0)
                
# EQUATIONS DE LA CHALEUR 
		A13 = self.create_edit("rho Cv dT/dt          : ", self.A13, self.edit_A13_event)
		A14 = self.create_edit("rho Cv U grad(T)      : ", self.A14, self.edit_A14_event) 
		A15 = self.create_edit("div(Ck grad(T))       : ", self.A15, self.edit_A15_event)
		A16 = self.create_edit("div(Ck_T grad(T))     : ", self.A16, self.edit_A16_event)
		A17 = self.create_edit("dissipation visqueuse : ", self.A17, self.edit_A17_event)
		A18 = self.create_edit("force de Joule        : ", self.A18, self.edit_A18_event)
		A19 = self.create_edit("force externe         : ", self.A19, self.edit_A19_event)
		
		pile2 = urwid.Pile([
		A13, 
		A14,
		A15,
		A16, 
		A17, 
		A18, 
		A19],
		focus_item=0)
                
# EQUATION DE TRANSPORT
		A20 = self.create_edit("dF/dt                 : ", self.A20, self.edit_A20_event)
		A21 = self.create_edit("U grad(F)             : ", self.A21, self.edit_A21_event)
		A22 = self.create_edit("force externe         : ", self.A22, self.edit_A22_event)
		A28 = self.create_edit("F                     : ", self.A28, self.edit_A28_event)
		
		pile3 = urwid.Pile([
		A20, 
		A21, 
		A22,
		A28],
		focus_item=0)

# EQUATION DE MAXWELL
		A23 = self.create_edit("mu dH/dt              : ", self.A23, self.edit_A23_event)
		A24 = self.create_edit("rot(rho rot(H))       : ", self.A24, self.edit_A24_event)
		A25 = self.create_edit("force de Ohm          : ", self.A25, self.edit_A25_event)
		A26 = self.create_edit("force externe         : ", self.A26, self.edit_A26_event)
		A27 = self.create_edit("mu div(H)             : ", self.A27, self.edit_A27_event)
		A42 = self.create_edit("dB/dt                 : ", self.A42, self.edit_A42_event)
		A43 = self.create_edit("rot(E)                : ", self.A43, self.edit_A43_event)
		A44 = self.create_edit("E                     : ", self.A44, self.edit_A44_event)
		A45 = self.create_edit("rho (rot( mu B))      : ", self.A45, self.edit_A45_event)
		
		pile4 = urwid.Pile([
		A23, 
		A24, 
		A25,
		A26, 
		A27, 
		A42, 
		A43,
		A44, 
		A45],
		focus_item=0)

# EQUATION DES MILIEUX POREUX
		A36 = self.create_edit("a^-1 U                : ", self.A36, self.edit_A36_event)
		A37 = self.create_edit("grad(P)               : ", self.A37, self.edit_A37_event)
		A38 = self.create_edit("div(U)                : ", self.A38, self.edit_A38_event)
		A39 = self.create_edit("c P                   : ", self.A39, self.edit_A39_event)
		A40 = self.create_edit("force externe         : ", self.A40, self.edit_A40_event)
		
		pile5 = urwid.Pile([
		A36, 
		A37, 
		A38,
		A39, 
		A40],
		focus_item=0)
		
		output = urwid.Columns([pile1, pile2, pile3, pile4, pile5], 0, focus_column=0)
		return output
		
		
# LES EVENEMENTS DES COEFFICIENTS ADIMENSIONNELS
	def edit_A1_event(self, w, text):
                self.A1 = text
                
	def edit_A2_event(self, w, text):
                self.A2 = text
                
	def edit_A3_event(self, w, text):
                self.A3 = text
                
	def edit_A4_event(self, w, text):
                self.A4 = text
                
	def edit_A5_event(self, w, text):
                self.A5 = text
                
	def edit_A6_event(self, w, text):
                self.A6 = text
                
	def edit_A7_event(self, w, text):
                self.A7 = text
                
	def edit_A8_event(self, w, text):
                self.A8 = text

	def edit_A9_event(self, w, text):
                self.A9 = text
                
	def edit_A10_event(self, w, text):
                self.A10 = text
                
	def edit_A11_event(self, w, text):
                self.A11 = text
                
	def edit_A12_event(self, w, text):
                self.A12 = text
                
	def edit_A13_event(self, w, text):
                self.A13 = text
                
        def edit_A14_event(self, w, text):
                self.A14 = text
                
	def edit_A15_event(self, w, text):
                self.A15 = text
                
	def edit_A16_event(self, w, text):
                self.A16 = text
                
	def edit_A17_event(self, w, text):
                self.A17 = text
                
	def edit_A18_event(self, w, text):
                self.A18 = text
                
	def edit_A19_event(self, w, text):
                self.A19 = text
                
	def edit_A20_event(self, w, text):
                self.A20 = text
                
	def edit_A21_event(self, w, text):
                self.A21 = text
                
	def edit_A22_event(self, w, text):
                self.A22 = text
                
	def edit_A23_event(self, w, text):
                self.A23 = text
                
	def edit_A24_event(self, w, text):
                self.A24 = text
                
	def edit_A25_event(self, w, text):
                self.A25 = text
                
	def edit_A26_event(self, w, text):
                self.A26 = text
                
	def edit_A27_event(self, w, text):
                self.A27 = text    
                
	def edit_A28_event(self, w, text):
                self.A28 = text        

	def edit_A29_event(self, w, text):
                self.A29 = text

	def edit_A30_event(self, w, text):
                self.A30 = text 

	def edit_A31_event(self, w, text):
                self.A31 = text 

	def edit_A32_event(self, w, text):
                self.A32 = text 

	def edit_A33_event(self, w, text):
                self.A33 = text 

	def edit_A34_event(self, w, text):
                self.A34 = text 

	def edit_A35_event(self, w, text):
                self.A35 = text

	def edit_A36_event(self, w, text):
                self.A36 = text 

	def edit_A37_event(self, w, text):
                self.A37 = text 

	def edit_A38_event(self, w, text):
                self.A38 = text 

	def edit_A39_event(self, w, text):
                self.A39 = text 

	def edit_A40_event(self, w, text):
                self.A40 = text 

	def edit_A41_event(self, w, text):
                self.A41 = text 

	def edit_A42_event(self, w, text):
                self.A42 = text 

	def edit_A43_event(self, w, text):
                self.A43 = text 

	def edit_A44_event(self, w, text):
                self.A44 = text 

	def edit_A45_event(self, w, text):
                self.A45 = text 
                
#======================================================================# 
	def Print_Option_Settings(self):
		Print_Option_Title=urwid.Text( [('title',"OPTIONS D'IMPRESSION")])
# DYNAMIQUE DES FLUIDES
		OptVar1_CheckBox=urwid.CheckBox("Viscosite", self.OptVar1.upper()=='.TRUE.', False, on_state_change=self.set_OptVar1_event)
		OptVar2_CheckBox=urwid.CheckBox("Viscosite turbulente", self.OptVar2.upper()=='.TRUE.', False, on_state_change=self.set_OptVar2_event)
		OptVar3_CheckBox=urwid.CheckBox("Densite", self.OptVar3.upper()=='.TRUE.', False, on_state_change=self.set_OptVar3_event)
		OptVar4_CheckBox=urwid.CheckBox("Gamma(U)_12", self.OptVar4.upper()=='.TRUE.', False, on_state_change=self.set_OptVar4_event)
		OptVar5_CheckBox=urwid.CheckBox("Gamma(U)_13", self.OptVar5.upper()=='.TRUE.', False, on_state_change=self.set_OptVar5_event)
		OptVar6_CheckBox=urwid.CheckBox("Gamma(U)_23", self.OptVar6.upper()=='.TRUE.', False, on_state_change=self.set_OptVar6_event)
		OptVar7_CheckBox=urwid.CheckBox("Rot(U)_1", self.OptVar7.upper()=='.TRUE.', False, on_state_change=self.set_OptVar7_event)
		OptVar8_CheckBox=urwid.CheckBox("Rot(U)_2", self.OptVar8.upper()=='.TRUE.', False, on_state_change=self.set_OptVar8_event)
		OptVar9_CheckBox=urwid.CheckBox("Rot(U)_3", self.OptVar9.upper()=='.TRUE.', False, on_state_change=self.set_OptVar9_event)
		OptVar10_CheckBox=urwid.CheckBox("Div(U)", self.OptVar10.upper()=='.TRUE.', False, on_state_change=self.set_OptVar10_event)
		OptVar24_CheckBox=urwid.CheckBox("Viscosite elastique", self.OptVar24.upper()=='.TRUE.', False, on_state_change=self.set_OptVar24_event)
		OptVar25_CheckBox=urwid.CheckBox("Temps de relaxation", self.OptVar25.upper()=='.TRUE.', False, on_state_change=self.set_OptVar25_event)
		
		pile1 = urwid.Pile([
		OptVar1_CheckBox, 
		OptVar2_CheckBox, 
		OptVar3_CheckBox, 
		OptVar4_CheckBox,
		OptVar5_CheckBox, 
		OptVar6_CheckBox,
		OptVar7_CheckBox, 
		OptVar8_CheckBox,
		OptVar9_CheckBox, 
		OptVar10_CheckBox,
		OptVar24_CheckBox, 
		OptVar25_CheckBox
		],
		focus_item=0)
		
# EQUATIONS DE LA CHALEUR
		OptVar11_CheckBox=urwid.CheckBox("Conductivite thermique", self.OptVar11.upper()=='.TRUE.', False, on_state_change=self.set_OptVar11_event)
		OptVar12_CheckBox=urwid.CheckBox("Chaleur specifique", self.OptVar12.upper()=='.TRUE.', False, on_state_change=self.set_OptVar12_event)
		OptVar13_CheckBox=urwid.CheckBox("Diffusivite thermique turbulente", self.OptVar13.upper()=='.TRUE.', False, on_state_change=self.set_OptVar13_event)
		
		pile2 = urwid.Pile([
		OptVar11_CheckBox, 
		OptVar12_CheckBox, 
		OptVar13_CheckBox],
		focus_item=0)
		
# EQUATIONS DE TRANSPORT
		OptVar14_CheckBox=urwid.CheckBox("Courbure", self.OptVar14.upper()=='.TRUE.', False, on_state_change=self.set_OptVar14_event)
		OptVar15_CheckBox=urwid.CheckBox("Force capillaire_1", self.OptVar15.upper()=='.TRUE.', False, on_state_change=self.set_OptVar15_event)
		OptVar16_CheckBox=urwid.CheckBox("Force capillaire_2", self.OptVar16.upper()=='.TRUE.', False, on_state_change=self.set_OptVar16_event)
		OptVar17_CheckBox=urwid.CheckBox("Force capillaire_3", self.OptVar17.upper()=='.TRUE.', False, on_state_change=self.set_OptVar17_event)
		
		pile3 = urwid.Pile([
		OptVar14_CheckBox, 
		OptVar15_CheckBox, 
		OptVar16_CheckBox,
		OptVar17_CheckBox],
		focus_item=0)
		
# EQUATION DE MAXWELL
		OptVar18_CheckBox=urwid.CheckBox("Permeabilite", self.OptVar18.upper()=='.TRUE.', False, on_state_change=self.set_OptVar18_event)
		OptVar19_CheckBox=urwid.CheckBox("Resistivite", self.OptVar19.upper()=='.TRUE.', False, on_state_change=self.set_OptVar19_event)
		OptVar20_CheckBox=urwid.CheckBox("Rot(H)_1", self.OptVar20.upper()=='.TRUE.', False, on_state_change=self.set_OptVar20_event)
		OptVar21_CheckBox=urwid.CheckBox("Rot(H)_2", self.OptVar21.upper()=='.TRUE.', False, on_state_change=self.set_OptVar21_event)
		OptVar22_CheckBox=urwid.CheckBox("Rot(H)_3", self.OptVar22.upper()=='.TRUE.', False, on_state_change=self.set_OptVar22_event)
		OptVar23_CheckBox=urwid.CheckBox("Div(H)", self.OptVar23.upper()=='.TRUE.', False, on_state_change=self.set_OptVar23_event)
		
		pile4 = urwid.Pile([
		OptVar18_CheckBox,
		OptVar19_CheckBox, 
		OptVar20_CheckBox,
		OptVar21_CheckBox,
		OptVar22_CheckBox, 
		OptVar23_CheckBox],
		focus_item=0)
		
		output = urwid.Columns([pile1, pile2, pile3, pile4], 0, focus_column=0)
		return output
		
		
# LES EVENEMENTS DES OPTIONS D'IMPRESSION
	def set_OptVar1_event(self, rb, state):
		if state:
			self.OptVar1 = '.TRUE.'
		else:
			self.OptVar1 = '.FALSE.'     
			
	def set_OptVar2_event(self, rb, state):
		if state:
			self.OptVar2 = '.TRUE.'	
		else:
			self.OptVar2 = '.FALSE.' 
			
	def set_OptVar3_event(self, rb, state):
		if state:
			self.OptVar3 = '.TRUE.'	
		else:
			self.OptVar3 = '.FALSE.' 
			
	def set_OptVar4_event(self, rb, state):
		if state:
			self.OptVar4 = '.TRUE.'	
		else:
			self.OptVar4 = '.FALSE.' 
			
	def set_OptVar5_event(self, rb, state):
		if state:
			self.OptVar5 = '.TRUE.'	
		else:
			self.OptVar5 = '.FALSE.' 
			
	def set_OptVar6_event(self, rb, state):
		if state:
			self.OptVar6 = '.TRUE.'	
		else:
			self.OptVar6 = '.FALSE.' 
			
	def set_OptVar7_event(self, rb, state):
		if state:
			self.OptVar7 = '.TRUE.'	
		else:
			self.OptVar7 = '.FALSE.' 
			
	def set_OptVar8_event(self, rb, state):
		if state:
			self.OptVar8 = '.TRUE.'	
		else:
			self.OptVar8 = '.FALSE.' 
			
	def set_OptVar9_event(self, rb, state):
		if state:
			self.OptVar9 = '.TRUE.'	
		else:
			self.OptVar9 = '.FALSE.' 
			
	def set_OptVar10_event(self, rb, state):
		if state:
			self.OptVar10 = '.TRUE.'	
		else:
			self.OptVar10 = '.FALSE.' 
			
	def set_OptVar11_event(self, rb, state):
		if state:
			self.OptVar11 = '.TRUE.'	
		else:
			self.OptVar11 = '.FALSE.' 
			
	def set_OptVar12_event(self, rb, state):
		if state:
			self.OptVar12 = '.TRUE.'	
		else:
			self.OptVar12 = '.FALSE.' 
			
	def set_OptVar13_event(self, rb, state):
		if state:
			self.OptVar13 = '.TRUE.'	
		else:
			self.OptVar13 = '.FALSE.' 
			
	def set_OptVar14_event(self, rb, state):
		if state:
			self.OptVar14 = '.TRUE.'	
		else:
			self.OptVar14 = '.FALSE.' 
			
	def set_OptVar15_event(self, rb, state):
		if state:
			self.OptVar15 = '.TRUE.'	
		else:
			self.OptVar15 = '.FALSE.'
			
	def set_OptVar16_event(self, rb, state):
		if state:
			self.OptVar16 = '.TRUE.'	
		else:
			self.OptVar16 = '.FALSE.' 
			
	def set_OptVar17_event(self, rb, state):
		if state:
			self.OptVar17 = '.TRUE.'	
		else:
			self.OptVar17 = '.FALSE.' 
			
	def set_OptVar18_event(self, rb, state):
		if state:
			self.OptVar18 = '.TRUE.'	
		else:
			self.OptVar18 = '.FALSE.' 
			
	def set_OptVar19_event(self, rb, state):
		if state:
			self.OptVar19 = '.TRUE.'	
		else:
			self.OptVar19 = '.FALSE.' 
			
	def set_OptVar20_event(self, rb, state):
		if state:
			self.OptVar20 = '.TRUE.'	
		else:
			self.OptVar20 = '.FALSE.' 
			
	def set_OptVar21_event(self, rb, state):
		if state:
			self.OptVar21 = '.TRUE.'	
		else:
			self.OptVar21 = '.FALSE.' 
			
	def set_OptVar22_event(self, rb, state):
		if state:
			self.OptVar22 = '.TRUE.'	
		else:
			self.OptVar22 = '.FALSE.'
			
	def set_OptVar23_event(self, rb, state):
		if state:
			self.OptVar23 = '.TRUE.'	
		else:
			self.OptVar23 = '.FALSE.'
			
	def set_OptVar24_event(self, rb, state):
		if state:
			self.OptVar24 = '.TRUE.'	
		else:
			self.OptVar24 = '.FALSE.'
			
	def set_OptVar25_event(self, rb, state):
		if state:
			self.OptVar25 = '.TRUE.'	
		else:
			self.OptVar25 = '.FALSE.'
			
			
# ACTIVATION DE L'INTEGRATION EN TEMPS ET CHOIS DES SCHEMAS
	def Unsteady_Settings(self):
		TIMESCHEME    = []
		BDFOPTION     = []
		TURBULENCEMOD = []
		
		Unsteady=urwid.CheckBox("Transitoire", self.Unsteady.upper()=='.TRUE.', False, on_state_change=self.set_Unsteady_event)
		Unsteady=urwid.AttrWrap(Unsteady, 'checkbox', 'checkbox')
		
		dt          = self.create_edit("    dt         : ", self.dt, self.edit_dt_event)
		maxTimeStep = self.create_edit("    nbTimeStep : ", self.maxTimeStep, self.edit_maxTimeStep_event)
		
		
		TimeScheme1 = self.create_radio_button(TIMESCHEME, 'BDF', self.TimeScheme.upper()=='BDF', self.set_TimeScheme_event)
		#self.TimeScheme_buttons.append( TimeScheme1 )
		
		standard = self.create_radio_button(BDFOPTION, '   Standard', self.adapt.upper()=='.FALSE.', self.set_BDFoption_event)
		order = self.create_edit("          Ordre (1 a 6) : ", self.order, self.edit_order_event)
		
		adapt = self.create_radio_button(BDFOPTION, '   Adaptatif', self.adapt.upper()=='.TRUE.', self.set_BDFoption_event)
		
		dtMin      = self.create_edit("          dtMin  : ", self.dtMin, self.edit_dtMin_event)
		dtRtol     = self.create_edit("          dtRtol : ", self.dtRtol, self.edit_dtRtol_event)
		dtAtol     = self.create_edit("          dtAtol : ", self.dtAtol, self.edit_dtAtol_event)
		
		Turbulence=urwid.CheckBox("Turbulence (LES)", self.Turbulence.upper()=='.TRUE.', False, on_state_change=self.set_Turbulence_event)
		Turbulence=urwid.AttrWrap(Turbulence, 'checkbox', 'checkbox')
		
		TurbulenceSMAG = self.create_radio_button(TURBULENCEMOD, '   SMAGORINSKY', self.TurbulenceModel.upper()=='SMAGORINSKY', self.set_TurbulenceSMAG_event)
		TurbulenceWALE = self.create_radio_button(TURBULENCEMOD, '   WALE', self.TurbulenceModel.upper()=='WALE', self.set_TurbulenceWALE_event)
		TurbulenceCS    = self.create_edit("          CS    : ", self.TurbulenceCS, self.edit_TurbulenceCS_event)
		TurbulenceDelta = self.create_edit("          delta : ", self.TurbulenceDelta, self.edit_TurbulenceDelta_event)
				
	
		pile1 = urwid.Pile([Unsteady,dt,maxTimeStep], focus_item=1)
		pile2 = urwid.Pile([BlankTitle, TimeScheme1, standard, order, BlankTitle, adapt, dtMin, dtRtol, dtAtol], focus_item=1)
		pile3 = urwid.Pile([BlankTitle, Turbulence, TurbulenceSMAG, TurbulenceWALE,TurbulenceCS,TurbulenceDelta], focus_item=1)
		
		Unsteady = urwid.Columns([pile1, pile2, pile3, Blank], 0, focus_column=0)
		
		return Unsteady      
		
# LES EVENEMENTS DE LA DEPENDENCE EN TEMPS
	def set_Unsteady_event(self, rb, state):
		if state:
			self.Unsteady = '.true.'
		else:
			self.Unsteady = '.false.'
			
	def edit_dt_event(self, w, text):
		self.dt = text
		
	def edit_maxTimeStep_event(self, w, text):
		self.maxTimeStep = text
			
	def set_TimeScheme_event(self, rb, state):
		if state:
			self.TimeScheme = rb.get_label()	
		
	def set_BDFoption_event(self, rb, state):
		if state:
			if rb.get_label().strip().upper() == 'STANDARD':
				self.standard  = '.TRUE.'
				self.adapt     = '.FALSE.'
			else:
				self.standard  = '.FALSE.'
				self.adapt     = '.TRUE.'
				
	def edit_order_event(self, w, text):
		self.order = text
		
	def edit_dtMin_event(self, w, text):
		self.dtMin = text
		
	def edit_dtRtol_event(self, w, text):
		self.dtRtol = text
		
	def edit_dtAtol_event(self, w, text):
		self.dtAtol = text
		
	def set_Turbulence_event(self, rb, state):
		if state:
			self.Turbulence = '.true.'
		else:
			self.Turbulence = '.false.'
		
	def set_TurbulenceSMAG_event(self, rb, state):
		if state:
			self.TurbulenceModel = 'SMAGORINSKY'
			
	def set_TurbulenceWALE_event(self, rb, state):
		if state:
			self.TurbulenceModel = 'WALE'
			
	def edit_TurbulenceCS_event(self, w, text):
		self.TurbulenceCS = text
		
	def edit_TurbulenceDelta_event(self, w, text):
		self.TurbulenceDelta = text
		
			
# SOLVEUR LINEAIRE
	def Linear_Solver_Settings(self):
		SOLVER   =[]
		RPRECOND = []
		LPRECOND = []
		ORDERING = []
		
		direct    = urwid.Text( [('subtitle',"Methodes dirtectes")])
		krylov    = urwid.Text( [('subtitle',"Methodes de krylov")])
		projeted  = urwid.Text( [('subtitle',"Methodes projetees")])
		parameter = urwid.Text( [('subtitle',"Options et parametres")])
		
		PDS        = self.create_radio_button(SOLVER, 'PDS', self.solver.upper()=='PDS', self.set_solver_event)
		UMF        = self.create_radio_button(SOLVER, 'UMF', self.solver.upper()=='UMF', self.set_solver_event)	
		CG         = self.create_radio_button(SOLVER, 'CG', self.solver.upper()=='CG', self.set_solver_event)
		MINRES     = self.create_radio_button(SOLVER, 'MINRES', self.solver.upper()=='MINRES', self.set_solver_event)
		SYMMLQ     = self.create_radio_button(SOLVER, 'SYMMLQ', self.solver.upper()=='SYMMLQ', self.set_solver_event)
		CGNR       = self.create_radio_button(SOLVER, 'CGNR', self.solver.upper()=='CGNR', self.set_solver_event)
		CGNE       = self.create_radio_button(SOLVER, 'CGNE', self.solver.upper()=='CGNE', self.set_solver_event)
		LSQR       = self.create_radio_button(SOLVER, 'LSQR', self.solver.upper()=='LSQR', self.set_solver_event)
		CGS        = self.create_radio_button(SOLVER, 'CGS', self.solver.upper()=='CGS', self.set_solver_event)
		BICG       = self.create_radio_button(SOLVER, 'BICG', self.solver.upper()=='BICG', self.set_solver_event)
		BICGSTAB   = self.create_radio_button(SOLVER, 'BICGSTAB', self.solver.upper()=='BICGSTAB', self.set_solver_event)
		BICGSTAB2  = self.create_radio_button(SOLVER, 'BICGSTAB2', self.solver.upper()=='BICGSTAB2', self.set_solver_event)
		QMR        = self.create_radio_button(SOLVER, 'QMR', self.solver.upper()=='QMR', self.set_solver_event)
		TFQMR      = self.create_radio_button(SOLVER, 'TFQMR', self.solver.upper()=='TFQMR', self.set_solver_event)
		GMRES      = self.create_radio_button(SOLVER, 'GMRES', self.solver.upper()=='GMRES', self.set_solver_event)
                GCR        = self.create_radio_button(SOLVER, 'GCR', self.solver.upper()=='GCR', self.set_solver_event)	
                
		PLSQR      = self.create_radio_button(SOLVER, 'PLSQR', self.solver.upper()=='PLSQR', self.set_solver_event)
		PBICGSTAB  = self.create_radio_button(SOLVER, 'PBICGSTAB', self.solver.upper()=='PBICGSTAB', self.set_solver_event)
		PTFQMR     = self.create_radio_button(SOLVER, 'PTFQMR', self.solver.upper()=='PTFQMR', self.set_solver_event)
		PCGS       = self.create_radio_button(SOLVER, 'PCGS', self.solver.upper()=='PCGS', self.set_solver_event)
		PBICGSTAB2 = self.create_radio_button(SOLVER, 'PBICGSTAB2', self.solver.upper()=='PBICGSTAB2', self.set_solver_event)
		PQMR       = self.create_radio_button(SOLVER, 'PQMR', self.solver.upper()=='PQMR', self.set_solver_event)
		PBICG      = self.create_radio_button(SOLVER, 'PBICG', self.solver.upper()=='PBICG', self.set_solver_event)
		PCG        = self.create_radio_button(SOLVER, 'PCG', self.solver.upper()=='PCG', self.set_solver_event)
		PMINRES    = self.create_radio_button(SOLVER, 'PMINRES', self.solver.upper()=='PMINRES', self.set_solver_event)
		PSYMMLQ    = self.create_radio_button(SOLVER, 'PSYMMLQ', self.solver.upper()=='PSYMMLQ', self.set_solver_event)
		PGCR       = self.create_radio_button(SOLVER, 'PGCR', self.solver.upper()=='PGCR', self.set_solver_event)
		PGMRES     = self.create_radio_button(SOLVER, 'PGMRES', self.solver.upper()=='PGMRES', self.set_solver_event)
		
		
		Reordering=urwid.CheckBox("Reordonnement des indices", self.Reordering.upper()=='.TRUE.', False, on_state_change=self.set_Reordering_event)
		Reordering=urwid.AttrWrap(Reordering, 'checkbox', 'checkbox')
		
		LPrecond=urwid.CheckBox("Preconditionneur a gauche", self.LPrecond.upper()=='.TRUE.', False, on_state_change=self.set_LPrecond_event)
		LPrecond=urwid.AttrWrap(LPrecond, 'checkbox', 'checkbox')
		
		LPType1 = self.create_radio_button(LPRECOND, '    ILUO', self.LPType.upper()=='ILUO', self.set_LPType_event)
		LPType2 = self.create_radio_button(LPRECOND, '    MILUP', self.LPType.upper()=='MILUP', self.set_LPType_event)
		LPType3 = self.create_radio_button(LPRECOND, '    SCHWARZ', self.LPType.upper()=='SCHWARZ', self.set_LPType_event)
		LPType4 = self.create_radio_button(LPRECOND, '    SCHWARZN', self.LPType.upper()=='SCHWARZN', self.set_LPType_event)
		LPType5 = self.create_radio_button(LPRECOND, '    SCHWARZP', self.LPType.upper()=='SCHWARZP', self.set_LPType_event)
		LPType6 = self.create_radio_button(LPRECOND, '    SCHWARZC', self.LPType.upper()=='SCHWARZC', self.set_LPType_event)
		
		RPrecond=urwid.CheckBox("Preconditionneur a droite", self.RPrecond.upper()=='.TRUE.', False, on_state_change=self.set_RPrecond_event)
		RPrecond=urwid.AttrWrap(RPrecond, 'checkbox', 'checkbox')
		
		RPType1 = self.create_radio_button(RPRECOND, '    ILUO', self.RPType.upper()=='ILUO', self.set_RPType_event)
		RPType2 = self.create_radio_button(RPRECOND, '    MILUP', self.RPType.upper()=='MILUP', self.set_RPType_event)
		RPType3 = self.create_radio_button(RPRECOND, '    SCHWARZ', self.RPType.upper()=='SCHWARZ', self.set_RPType_event)
		RPType4 = self.create_radio_button(RPRECOND, '    SCHWARZN', self.RPType.upper()=='SCHWARZN', self.set_RPType_event)
		RPType5 = self.create_radio_button(RPRECOND, '    SCHWARZP', self.RPType.upper()=='SCHWARZP', self.set_RPType_event)
		RPType6 = self.create_radio_button(RPRECOND, '    SCHWARZC', self.RPType.upper()=='SCHWARZC', self.set_RPType_event)
		
		param         = urwid.Text( [('subtitle',"Parametres")])
		maxfil        = self.create_edit("   N/P_N  : ", self.Maxfil, self.edit_maxfil_event)
		
		Tolerances    = urwid.Text( [('subtitle',"Tolerances")])
		atol          = self.create_edit("   atol   : ", self.atol, self.edit_atol_event)
                maxTol        = self.create_edit("   maxTol : ", self.maxTol, self.edit_maxTol_event)
                

		
		
		#if(rules.PARDISO_MKL == 1 or rules.PARDISO_PRJ == 1):
			#pile1 = urwid.Pile([direct, PDS, UMF], focus_item=1)
		#else:
			#pile1 = urwid.Pile([direct, UMF], focus_item=1)
			
		pile1 = urwid.Pile([direct])
			
		pile2 = urwid.Pile([krylov, CG, MINRES, SYMMLQ, CGS, BICG, BICGSTAB, BICGSTAB2, QMR, TFQMR, GMRES, GCR], focus_item=1)
		pile3 = urwid.Pile([projeted, PCG, PMINRES, PSYMMLQ, PCGS, PBICG, PBICGSTAB, PBICGSTAB2, PQMR, PTFQMR, PGMRES, PGCR], focus_item=1) 
		
		pile4 = urwid.Pile([parameter, Reordering, BlankTitle, LPrecond,LPType1,LPType2,LPType3,LPType4,LPType5,LPType6,BlankTitle,
		      RPrecond,RPType1,RPType2,RPType3,RPType4,RPType5,RPType6,BlankTitle, param, maxfil, BlankTitle, Tolerances,atol,maxTol], focus_item=1)
		
		solver = urwid.Columns([pile1, pile2, pile4],0, focus_column=1)
		
		return solver
		
		
# GESTION DES EVENEMENTS DU SOLVEUR LINEAIRE
	def set_solver_event(self, rb, state):
		if state:
			self.solver = rb.get_label().strip().upper()
			if(self.solver.upper() == 'PDS' or self.solver.upper() == 'UMF'):
				self.krylov    = '.false.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				#self.LPrecondCB.set_state(False, do_callback=True)
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'CG' or self.solver.upper() == 'MINRES' or self.solver.upper() == 'SYMMLQ'):
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'PCG' or self.solver.upper() == 'PMINRES' or self.solver.upper() == 'PSYMMLQ'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
			
			elif(self.solver.upper() == 'PBICGSTAB' or self.solver.upper() == 'PTFQMR' or self.solver.upper() == 'PCGS'
			or self.solver.upper() == 'PBICG' or self.solver.upper() == 'PBICGSTAB2' or self.solver.upper() == 'PLSQR'
			or self.solver.upper() == 'PQMR' or self.solver.upper() == 'PGMRES' or self.solver.upper() == 'PGCR'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				
			else:
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'
				
	def set_Reordering_event(self, rb, state):
                if state:
                        self.Reordering = '.true.'
                else:
                        self.Reordering = '.false.'


	def set_LPrecond_event(self, rb, state):
		if state:
			self.LPrecond = '.true.'
		else:
			self.LPrecond = '.false.'
			
	def set_LPType_event(self, rb, state):
		if state:
			self.LPType = rb.get_label().strip()
			
	def set_RPrecond_event(self, rb, state):
		if state:
			self.RPrecond = '.true.'
		else:
			self.RPrecond = '.false.'
				
	def set_RPType_event(self, rb, state):
		if state:
			self.RPType = rb.get_label().strip()

        def edit_maxfil_event(self, w, text):
		self.Maxfil = text
		
	def edit_atol_event(self, w, text):
		self.atol = text
		
	def edit_maxTol_event(self, w, text):
		self.maxTol = text		
		
		
# SOLVEUR NON LINEAIRE
	def Nonlinear_Solver_Settings(self):
		SolTol    = self.create_edit("SolTol             : ", self.SolTol, self.edit_SolTol_event)
                ResTol    = self.create_edit("ResTol             : ", self.ResTol, self.edit_ResTol_event)
                
		maxPicard = self.create_edit("maxPicard          : ", self.maxPicard, self.edit_maxPicard_event)
                maxNewton = self.create_edit("maxNewton          : ", self.maxNewton, self.edit_maxNewton_event)
                
                PrecDeg   = self.create_edit("Degre de precision : ", self.PrecDeg, self.edit_PrecDeg_event)
		DGTitle = urwid.Text( [('subtitle',"DG Solveur")])
		SolTol1   = self.create_edit("SolTol             : ", self.DGSolTol, self.edit_DGSolTol_event)
                ResTol1    = self.create_edit("ResTol             : ", self.DGResTol, self.edit_DGResTol_event)
                
		maxPicard1 = self.create_edit("maxPicard          : ", self.DGmaxIter, self.edit_DGmaxIter_event)
                
		pile1 = urwid.Pile([SolTol,ResTol,maxPicard,maxNewton,PrecDeg,BlankTitle,DGTitle,SolTol1,ResTol1,maxPicard1], focus_item=0)
		
		
		solver = urwid.Columns([pile1, Blank, Blank, Blank],0, focus_column=0)
		
		return solver       
                
                
                
	def edit_maxPicard_event(self, w, text):
		self.maxPicard = text
		
	def edit_maxNewton_event(self, w, text):
		self.maxNewton = text
		
	def edit_SolTol_event(self, w, text):
		self.SolTol = text
		
	def edit_ResTol_event(self, w, text):
		self.ResTol = text
		
	def edit_PrecDeg_event(self, w, text):
                self.PrecDeg = text
		
	def edit_DGSolTol_event(self, w, text):
		self.DGSolTol = text
		
	def edit_DGResTol_event(self, w, text):
		self.DGResTol = text
		
	def edit_DGmaxIter_event(self, w, text):
		self.DGmaxIter = text
		
	
#======================================================================#
# CONSTRUCTION DE L'INTERFACE
	def setup_view(self):
		lst = []
		self.filenameEdit = self.create_edit(" Nom du fichier (sans extension) : ", self.dataFilename, self.edit_filename_event)
		self.filenameEdit = urwid.Padding(self.filenameEdit,'left')
		lst.append(self.filenameEdit)
		
		lst.append(urwid.Divider())
		lst.append(urwid.Text([('title',"EQUATIONS")],align='left'))
		equations  = self.EquatioFD_Settings()
		lst.append(equations)
		
		lst.append(urwid.Divider())
		lst.append(urwid.Text([('title',"OPTIONS ET PARAMETRES")],align='left'))
		options  = self.Equations_Options_Settings()
		lst.append(options)
		
		lst.append(urwid.Divider())
		lst.append(urwid.Text([('title',"ELEMENTS")],align='left'))
		elements  = self.Elements_Settings()
		lst.append(elements)
		
		lst.append(urwid.Divider())
		lst.append(urwid.Text([('title',"ADIMENSIONALISATION")],align='left'))
		adimension  = self.Adimensional_Settings()
		lst.append(adimension)
		
		lst.append(urwid.Divider())
		lst.append(urwid.Text([('title',"OPTIONS D'IMPRESSION")],align='left'))
		printoption  = self.Print_Option_Settings()
		lst.append(printoption)
		
		lst.append(urwid.Divider())
		
		lst.append(urwid.Text([('title',"DEPEMDENCE EN TEMPS")],align='left'))
		unsteady = self.Unsteady_Settings()
		lst.append(unsteady)
		
		lst.append(urwid.Divider())
		
		lst.append(urwid.Text([('title',"SOLVEUR LINEAIRE")],align='left'))
		linear_solver = self.Linear_Solver_Settings()
		lst.append(linear_solver)
		
		lst.append(urwid.Divider())
		
		lst.append(urwid.Text([('title',"SOLVEUR NON LINEAIRE")],align='left'))
		nonlinear_solver = self.Nonlinear_Solver_Settings()
		lst.append(nonlinear_solver)
		
		lst.append(urwid.Divider())	
		bdy = urwid.ListBox(urwid.SimpleListWalker(lst))
		
		# Frame
		bdy = urwid.AttrWrap(bdy, 'body')
		hdr = urwid.Text("DARYL3D", align='center')
		hdr = urwid.AttrWrap(hdr, 'header')
		ftr = urwid.Text("F5 [Sauvegarder]        F8 [Sauvegarder et Quitter]        Esc [Quitter]", align='center')
		ftr = urwid.AttrWrap(ftr, 'footer')
		bdy = urwid.Frame(header=hdr, body=bdy, footer=ftr)

		return bdy

# LE MAIN
	def main(self,filename):
		self.initialize()
		
		if(filename == ''):
			self.initDataFile()
		else:
			try:
				FileIn = open(filename.strip()+'.data','r')
			except:
				self.initDataFile()
				self.dataFilename = filename.strip()
			else:
				FileIn.close()
				self.loadDataFile(filename)
			
		self.loop = urwid.MainLoop(self.setup_view(), self.palette, urwid.raw_display.Screen(), handle_mouse=True, unhandled_input=self.unhandled_input)
		self.loop.run()
		
				
	def unhandled_input(self, key):
		if key == 'esc':
			raise urwid.ExitMainLoop()
		
		elif key == 'f5':
			self.printDataFile()
			
		elif key == 'f8':
			self.printDataFile()
			raise urwid.ExitMainLoop()
		
	def initialize(self):
		self.FD_Stokes       = '.FALSE.'
		self.FD_Element         = 'MINI'
		self.VE_Element         = 'P1'
		self.FD_Gravity         = '.FALSE.'
		self.FD_Convection      = '.FALSE.'
		self.FD_Viscoel         = '.FALSE.'
		self.FD_Viscoel_Model   = 'MAXWELL'
		self.FD_Viscoel_Form    = 'CLASSIQUE'
		self.FD_Centrifugal     = '.FALSE.'
		self.FD_Coriolis        = '.FALSE.'
		self.FD_CapForce        = '.FALSE.'
		self.FD_Lorentz         = '.FALSE.'
		self.FD_External        = '.FALSE.'
		self.A1                 = '1.0d0'
		self.A2                 = '1.0d0'
		self.A3                 = '1.0d0'
		self.A4                 = '1.0d0'
		self.A5                 = '1.0d0'
		self.A6                 = '1.0d0'
		self.A7                 = '1.0d0'
		self.A8                 = '1.0d0'
		self.A9                 = '1.0d0'
		self.A10                = '1.0d0'
		self.A11                = '1.0d0'
		self.A12                = '1.0d0'
		self.OptVar1            = '.FALSE.'
		self.OptVar2            = '.FALSE.'
		self.OptVar3            = '.FALSE.'
		self.OptVar4            = '.FALSE.'
		self.OptVar5            = '.FALSE.'
		self.OptVar6            = '.FALSE.'
		self.OptVar7            = '.FALSE.'
		self.OptVar8            = '.FALSE.'
		self.OptVar9            = '.FALSE.'
		self.OptVar10           = '.FALSE.'
		
		self.HT_Heat       	= '.FALSE.'
		self.HT_Element         = 'P1'
		self.HT_Convection      = '.FALSE.'
		self.HT_ViscDiss        = '.FALSE.'
		self.HT_Joule           = '.FALSE.'
		self.HT_External        = '.FALSE.'
		self.A13                = '1.0d0'
		self.A14                = '1.0d0'
		self.A15                = '1.0d0'
		self.A16                = '1.0d0'
		self.A17                = '1.0d0'
		self.A18                = '1.0d0'
		self.A19                = '1.0d0'
		self.OptVar11           = '.FALSE.'
		self.OptVar12           = '.FALSE.'
		self.OptVar13           = '.FALSE.'

		self.TR_Transport       = '.FALSE.'
		self.TR_Element         = 'P1'
		self.TR_External        = '.FALSE.'
		self.TR_SUPG            = '.FALSE.'
		self.TR_DG              = '.FALSE.'
		self.TR_DG_SL           = '.FALSE.'
		self.TR_DG_SL_Type      = 'ZHANG-SHU'
		self.TR_eps             = '1.0d-1'
		self.TR_DIFFTOL         = '1.0d6'
		self.TR_Recovery        = 'DL2P'
		self.TR_NbFluid         = '1'
		self.A20                = '1.0d0'
		self.A21                = '1.0d0'
		self.A22                = '1.0d0'
		self.OptVar14           = '.FALSE.'
		self.OptVar15           = '.FALSE.'
		self.OptVar16           = '.FALSE.'
		self.OptVar17           = '.FALSE.'
		self.TR_Masse           = '.FALSE.'
		self.A28                = '1.0d0'
		
		self.EM_Maxwell         = '.FALSE.'
		self.EM_Element         = 'N1'
		self.EM_Ohm             = '.FALSE.'
		self.EM_External        = '.FALSE.'
		self.EM_Mixte           = '.FALSE.'
		self.EM_Regularisee     = '.FALSE.'
		self.EM_eps             = '1.0d-8'
		self.A23                = '1.0d0'
		self.A24                = '1.0d0'
		self.A25                = '1.0d0'
		self.A26                = '1.0d0'
		self.A27                = '1.0d0'
		self.OptVar18           = '.FALSE.'
		self.OptVar19           = '.FALSE.'
		self.OptVar20           = '.FALSE.'
		self.OptVar21           = '.FALSE.'
		self.OptVar22           = '.FALSE.'
		self.OptVar23           = '.FALSE.'
		
		self.Turbulence         = '.FALSE.'
		self.TurbulenceModel    = 'LES'
		self.TurbulenceCS       = '1.0d-1'
		self.TurbulenceDelta    = '5.0d-2'
		
		self.Unsteady           = '.FALSE.'
		self.TimeScheme         = 'BDF'
		self.maxTimeStep        = '10'
		self.order              = '2'
		self.adapt              = '.FALSE.'
		self.dt                 = '1.0D-2'
		self.dtMin              = '1.0D-8'
		self.dtRtol             = '0.0d0'
		self.dtAtol             = '1.0d-3'
		
		self.solver             = 'GMRES'
		self.krylov             = '.FALSE.'
		self.pkrylov            = '.FALSE.'
		self.LPrecond           = '.FALSE.'
		self.LPType             = 'SCHWARZP'
		self.RPrecond           = '.TRUE.'
		self.RPType             = 'SCHWARZP'
		self.Reordering         = '.FALSE.'
		self.Maxfil             = '2'
		self.maxTol             = '1.0d-1'
		self.atol               = '1.0d-7'
		
		self.maxPicard          = '15'
		self.maxNewton          = '10'
		self.SolTol             = '1.0d-5'
		self.ResTol             = '1.0d-6'

		self.DGSolTol           = '1.0d-5'
		self.DGResTol           = '1.0d-6'
		self.DGmaxIter          = '100'
		
		self.PrecDeg            = '5'

		self.FD_Boussinesq      = '.FALSE.'
		self.FD_BoussRefTemp    = '1.0d0'
		self.A29                = '1.0d0'
		self.A30                = '1.0d0'
		self.A31                = '1.0d0'
		self.A32                = '1.0d0'
		self.A33                = '1.0d0'
		self.A34                = '1.0d0'
		self.A35                = '1.0d0'
		self.FD_Viscoel         = '.FALSE.'	
		self.VE_SUPG            = '.FALSE.'
		self.VE_DG              = '.FALSE.'	
		self.VE_alpha           = '1.0d0'
		self.OptVar24           = '.FALSE.'
		self.OptVar25           = '.FALSE.'		

		self.PM_Darcy           = '.FALSE.'
		self.PM_External        = '.FALSE.'
		self.PM_Element         = 'RT1P0'
		self.A36                = '1.0d0'
		self.A37                = '1.0d0'
		self.A38                = '1.0d0'
		self.A39                = '1.0d0'
		self.A40                = '1.0d0'
		self.VE_BETA            = '1.0d0'
		self.VE_STABH           = '.FALSE.'	
		self.VE_Element         = 'P1'
		self.VE_DVESS           = '.FALSE.'	
		self.A41                = '1.0d0'
		self.EM_DG              = '.FALSE.'	
		self.A42                = '1.0d0'
		self.A43                = '1.0d0'
		self.A44                = '1.0d0'	
		self.A45                = '1.0d0'
		self.EM_ElementDG       = 'P1P1'
		
		
#======================================================================#
		
#======================================================================#
def DarylUIMain():
	nargc = 0
	args  = sys.argv[1:]
	nbArgs = len(args)
	
	if(nbArgs == 0):
		filename = ''
	elif(nbArgs == 1):
		currArg = args[0]
		currArg = currArg.split('.')
		length  = len(currArg)
		
		if(currArg[length-1] != 'data'):
			print args[0]
			print 'Format de fichier non supporte.'
			return 1
		
		filename = currArg[0]
	else:
		print "\nERREUR : Trop de parametres en entrees\n"
		return 1
	
	DarylDisplay().main(filename)
	return 0
	
if '__main__'==__name__:
	DarylUIMain()