.. -*- coding: utf-8; mode:rst -*-

Version 2020.03.0
-----------------

- Nombre de GLL enlev\'e des fichiers mat.dat et mater.in

- ngll defini dans input.spec (un seul valeur)

Version 2016.11.0
-----------------

- Loi materiau non-lin\'eaire

- Les PML peuvent être d\'efinies sur plusieurs couches.

- Mise en donn\'ees :

  - On peut maintenant sp\'ecifier des grilles cart\'esiennes de
    propri\'et\'es mat\'eriaux qui seront interpol\'ees sur le maillage
    SEM. (uniformisation des champs al\'eatoires, modèles EarthChunk,
    PREM, etc...)

  - On peut d\'efinir des Ondes Planes, conditions de Neumann et de Dirichlet sur les surfaces
    du maillage

- Sorties :

  - (snapshots et capteurs) : ajout de l'energie d'onde P et S, et des
    tenseurs de contraintes. Possibilit\'e de sortir les d\'eriv\'ees spatiales du
    d\'eplacement pour les capteurs.

  - S\'election des types de sorties depuis le fichier ``input.spec``

  - On distingue des champs aux noeuds et aux mailles

- Optimisation du code :

  - restructuration du stockage interne des donn\'ees pour permettre la vectorisation
    sur les architectures modernes

  - Compilation avec gfortran 6.2 / Intel 17

- Partitionneur :

  - optimisations, r\'e\'ecriture.

  - \'equilibrage de charge : prise en compte de coût diff\'erent selon le type de maille
    (solide, fluide, solide PML, fluide PML)

  - le mailleur automatique (cube) peu d\'efinir des PMLs sur plusieurs couches

  - lecture de maillage au format Abaqus, UNV, HDF5, GMSH

- G\'en\'eration de champs al\'eatoire :

  - la g\'en\'eration est maintenant ind\'ependante du lancement de SEM.

  - La mise en donn\'ees s'appuie sur la lecture de champ cart\'esiens avec interpolation

  - La g\'en\'eration des champs est parall\'elis\'ee

- SEM2D : partitionneur, introduction d'\'el\'ements de type DG, PML convolutionnelles.

- Documentation : mise à jour et compl\'ements

Travaux en cours:

- Optimisation : parall\'elisation hybride OpenMP

- Compilation en mode simple pr\'ecision

- PML Convolutionnelles (3D)

Statistiques :

539 fichiers modifi\'es,
104879 insertions de lignes,
26981 suppressions,
10 contributeurs.

Version 2015.02.1
-----------------

- Correction de bugs

Version 2015.02.0
-----------------

Ci-dessous sont recens\'ees les nouveaut\'es et modifications apport\'ees
depuis la dernière version :

- D\'eveloppement d'un partitionneur pour SEM 2D / C++ (LA)

- Entr\'ees/sorties HDF5 pour SEM2D, sauvegarde de l'acc\'el\'eration dans les snapshots (LA)

- Nouvelle option (``dim``) obligatoire, permet :

  - la direction des pulses est maintenant un vecteur quelconque.

  - les vecteurs sont sp\'ecifi\'es en 2D pour Sem2D (``dim=2``) et non plus en X (Y=0) Z.

  - tenseur moment quelconque en 2D

- Nouveau format pour la sp\'ecification des capteurs (int\'egr\'e à ``input.spec``)

- Model global EarthChunk (ML)

- Calcul de l'\'energie totale pour Sem 2D (ST) (option ``output_total_energy``)

- Mailleur et SEM3D :

  - condition de type Dirichlet (P=0) pour les fluides (LG)

- G\'en\'eration de champs al\'eatoires de propri\'et\'es pour les paramètres de Lam\'e (RC, ECP)

- Corrections de bug :

  - Compilation en mode MPI=off.

  - Position des r\'ecepteurs, r\'ecepteurs et sources dans les \'el\'ements à 27 noeuds.

  - Fin de calcul pour diff\'erents cas (Solide-Fluide, Solide-Fluide avec att\'enuation).

  - Calcul des coefficients utilis\'es pour l'att\'enuation. (LG)

  - Protection/reprise pour les cas Solide-Fluide.

  - Les paramètres d'int\'egration de Newmark sont toujours fix\'es, mais
    ne l'\'etaient pas pour les PMLs, on pouvait donc avoir un jeu de
    paramètres diff\'erents pour le milieu solide et le milieu
    solide+PML.

- Performance :

  - Regroupement des sorties par groupes de processeurs (option ``group_outputs``).

  - SEM2D, sauvegarde par blocs des capteurs.

  - Format HDF5 pour les capteurs.

  - Optimisation mailleur 3D pour les gros cas (LG).

  - Optimisation routine de calcul de l'att\'enuation.

Version 2013.12
---------------

- Stabilisation des \'el\'ements fluides et couplage fluide/solide.

- Nouvelles fonctions d'\'evolution temporelle des sources (square, tanh, ...)

- La limite maximum du nombre de processeurs g\'er\'es par le mailleur est
  port\'ee à 8192 (1024 pr\'ec\'edemment). La consommation m\'emoire excessive
  (en nombre de processeurs * nombre de mailles) est r\'esolue. On a
  maintenant une consommation proportionnelle à : nombre de mailles x
  nombre de processeurs voisins.

- Un paramètre ``amplitude`` global pour toutes les fonctions temporelles est ajout\'e.

- La d\'ependance sur la librairie HDF5 est maintenant obligatoire.

- Le mailleur accepte un format HDF5 (d'un structure semblable au format UNV) en entr\'ee.
  Cela permet de g\'erer de gros maillages, beaucoup trop longs à lire dans un format texte.

- Limitation du nombre de sorties texte du code pour passer des codes sur un grand nombre
  de processeurs.

- Bugfix: le paramètre ``mpml`` \'etait ignor\'e.

- Bugfix: le mailleur ne lib\'erait pas imm\'ediatement les ressources
  HDF5, ce qui induisait des temps très longs de flush en fin de
  job pour les gros maillages.

  Ce temps \'etant d\'ecompt\'e après l'\'epilogue MPI (ie après l'appel à ``MPI_Finalize``),
  le processus \'etait consid\'er\'e comme bloqu\'e et tu\'e avant la fin par ``mpirun``.

- Bugfix: les paramètres d'att\'enuation n'\'etaient pas correctement
  sauvegard\'es dans les fichiers de protection/reprise.

- Les sorties ont \'et\'e mutualis\'ees par groupe de processeurs, permettant d'avoir
  une sortie par noeud de calcul, plutôt qu'une sortie par processus MPI.

- Bugfix : pour les fluides, les excitations sont pond\'er\'ees par :math:`\lambda` et plus :math:`\rho`.

- Fluide : on assure la continuit\'e de :math:`\rho{}\phi` et non plus :math:`\phi` seul.

- Mailleur: on peut mailler un milieu stratifi\'e simple.

- SEM2D : mutualisation de code, utilisation du nouveau format de fichier d'entr\'ee commun avec SEM3D.

- Nouveaux champs en sortie des snapshots : pression et acc\'el\'eration.

- Optimisation : concerne le calcul des forces solides sans Acoef.

  Le calcul des d\'eriv\'ees spatiales a maintenant des cas particuliers
  pour ngll=5 et 7. Au delà de 10, l'ancienne m\'ethode avec DGEMM
  optimis\'ee (MKL) devient plus int\'eressante.

- Correction d'une fuite m\'emoire (à l'initialisation) dans l'allocation des capteurs.

Version 2013.04
---------------

Cette version r\'esulte de l'int\'egration dans :program:`RegSEM.U` de :

- des modifications apport\'ees par la version interne CEA,

- des \'el\'ements fluides d\'evelopp\'es dans une autre version issue de :program:`RegSEM.U`,

- de nouveaux d\'eveloppements destin\'es à simplifier l'utilisation et la
  maintenance du code.


Les nouveaut\'es
~~~~~~~~~~~~~~~~

On liste ici les nouvelles fonctionnalit\'es par rapport à :program:`RegSEM.U`.

Fonctionnalit\'es du code :

- (:program:`SEM3D`) Introduction d'\'el\'ements de type fluide, avec couplage fluide-solide.

- Introduction d'un m\'ecanisme d'amortissement sismique. On sp\'ecifie :math:`Q_\kappa`
  et :math:`Q_\mu` dans le fichier mat\'eriau. La bande de fr\'equence et le
  param\'etrage du filtre sont d\'etermin\'es par le fichier de configuration.

- Nouvelles formes d'onde pour les sources (Benchmark E2VP, Benchmark
  SPICE, sinus).

- Une variante des PML (MPML) avec son paramètre associ\'e a \'et\'e
  introduite. Ceci afin de r\'egler des problèmes d'instabilit\'es
  constat\'es sur certains cas.

- Un mode couplage optionnel avec un code externe.

- On peut maintenant faire des sorties snapshots partielles. Le fichier
  ``input.spec`` permet de d\'ecrire simplement une s\'election de mailles
  à inclure dans les sorties.

Entr\'ees/sorties :

- (MESH) Lecture des maillages au format unv.

- (:program:`SEM3D`, :program:`SEM2D`) Un nouveau format de fichier d'entr\'ee (input.spec) :

  L'ancien format \'etait très confus : une liste de valeurs lues de
  manière aveugle par les codes. Chaque code lisait ses paramètres
  dans un ordre pr\'e-\'etabli. Il \'etait impossible de r\'eutiliser un
  fichier de config d'une version à l'autre.

  D\'esormais les paramètres sont identifi\'es par des mots-clefs. Ainsi
  un paramètre inconnu est soit ignor\'e soit g\'enère une erreur.

  Les sources sont d\'ecrites dans ce format.

- Les snapshots sont au format :program:`HDF5` :

  Le code g\'enère en plus des fichiers :program:`HDF5`, un fichier XML (format
  XDMF) qui permet d'ouvrir directement les sorties dans :program:`Paraview` ou
  :program:`Ensight` (v10).

- Les maillages en entr\'ee sont \'egalement au format :program:`HDF5` :

  Des problèmes de num\'erotation apparaissaient avec des gros maillages
  (utilisation du format ``I6`` pour les entiers). De plus, chacune des
  versions utilisait une variante subtile du même format texte (une
  ligne d'espacement pour l'un, un champ suppl\'ementaire pour une
  autre...).

  Les identifiants sont maintenant des entiers 32 bits permettant de
  d\'ecrire 2 milliards de noeuds uniques, et le format utilise par
  d\'efaut la compression gzip.

- Nouveau format pour le fichier des capteurs/traces :

  On a conserv\'e le format de la version CEA, plus g\'en\'eral. Dans une
  prochaine version ce fichier migrera vers un format semblable à
  celui de ``input.spec``.

- Le format des backups est d\'esormais :program:`HDF5` (protection/reprise).

  Ce d\'eveloppement a \'et\'e effectu\'e pour faire passer un cas HPC. Le
  temps de cr\'eation d'un backup pour ce cas est pass\'e de 2H à 5min.

Optimisations :

- Optimisation des communications :

  L'algorithme d'\'echange inter-processeur a \'et\'e entièrement revu pour
  utiliser des communications asynchrones. Il n'y a plus de risque
  d'interblocage occasionnel et les performances sont accrues.

- Optimisation de la consommation m\'emoire :

  Les mailles non-PML consommaient inutilement de la m\'emoire en
  stockant des pointeurs (non-allou\'es) vers des tableaux concernant
  uniquement les mailles PML.

  Une structure sp\'ecifique PML a \'et\'e introduite. Celle-ci n'est
  allou\'ee qu'au besoin uniquement pour les \'el\'ements contenant des PML.
  La m\'emoire utilis\'ee est r\'eduite à l'espace d'un seul pointeur par
  \'el\'ement au lieu d'une dizaine.

- L'utilisation de la librairie :program:`HDF5` permet d'optimiser grandement les
  Entr\'ees/Sorties pour les gros cas de calcul.


Autres :

- Am\'eliorations du mailleur int\'egr\'e :

  On utilise :program:`Metis` 5.x comme partitionneur. Ceci permet d'utiliser une
  topologie connectant toutes les mailles adjacentes (ayant au moins
  un vertex commun) contrairement à la version pr\'ec\'edente qui ne
  consid\'erait que les faces.

  Le mailleur g\'enère ses maillages au format :program:`HDF5` attendu par SEM.

  De nombreuses optimisations et restructurations du code ont \'et\'e
  effectu\'ees acc\'el\'erant le traitement.

- Introduction d'un r\'epertoire de cas tests de non-r\'egression et de
  benchmarks.

  Des cas d'exemples d'utilisation de :program:`SEM3D` se trouvent dans ``SEM3D/TESTS``.

- Compilation des sources avec :program:`CMake` :

  :program:`CMake` est un outil (comme autotools) permettant de g\'en\'erer des Makefiles.
  (voir :ref:`installation` ).

- Correction des FPML.

- (:program:`SEM3D`) : le code a \'et\'e factoris\'e (suppression des duplications,
  r\'eorganisations, simplifications) en plusieurs endroits.

