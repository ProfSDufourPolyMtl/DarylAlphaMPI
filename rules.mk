# Compiler pour utiliser Pardiso (non inclus / proprietaire)

# Utiliser la version de Pardiso fournie dans la librairie MKL d'Intel. 
# Il faut posseder un license proprietaire : http://software.intel.com/en-us/intel-compilers
PARDISO_MKL = 0

# Utiliser la version de Pardiso fournie sur le site du projet Pardiso. 
# Il faut s'inscrire pour obtenir une license node-lock pour 1 an : http://www.pardiso-project.org/
PARDISO_PRJ = 1

# Compilation des methodes projetees. (non incluses dans la version Maxwell)
PROJ_KRYLOV = 0

# La librairie HSL (non incluse/inscription + telechargement) 
# Doivent etre presetes. Un modification du format ZD11 est necessaire voir README.
# Il faut s'inscrire et telecharger les fichiers lister dans le Makefile : http://www.hsl.rl.ac.uk/
HSL = 1

# La librairie MPI (incluse/gnu)
# http://www.mpich.org/
MPI = 1

# La librairie metis/parmetis (incluse/gnu)
# http://glaros.dtc.umn.edu/gkhome/views/metis
METIS = 1

## NOTE :
# Si vous avez une version restreinte du code ces options doivent demeurer inchangees. 
# Le cas echeant la compilation ne se terminera pas correctement. A moins d'ajouter 
# les parties manquantes.
