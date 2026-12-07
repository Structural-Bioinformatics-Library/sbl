# Biomolecule_representation : notes de travail

*Notes des 14 et 15 octobre 2026, branche `exp/NS`. Les numéros de ligne cités correspondent à l'arbre de travail du 15 octobre (commit `d9110ca8ff` et modifications en cours).*

**En bref**

- La section 1 décrit les types qui vont du fichier PDB/mmCIF aux protéines et acides nucléiques (§1.1 à §1.10), puis les autres représentations de molécules de la SBL (§1.11).
- La section 2 liste les problèmes trouvés en lisant le code. Aucun n'a été reproduit à l'exécution : le statut de chacun est indiqué.
- La section 3 propose les variables d'une structure globale `T_Biomolecular_complex`.

## 1. Les types de données de la SBL, du fichier aux protéines

Cette section décrit, couche par couche, les types qui interviennent entre la lecture d'un fichier PDB/mmCIF et les représentations de protéines et d'acides nucléiques. Pour chacun : ce qu'il représente et les variables qu'il contient.

### 1.1 `Molecular_system` : le fichier PDB/mmCIF tel quel

Package `Molecular_system`, héritage d'ESBTL. C'est **la hiérarchie du fichier, coordonnées comprises**. Elle n'a aucune notion de liaison ni de polymère.

```
Molecular_system
 └─ models   : std::map<int, Model>                        (clé : numéro de modèle)
     └─ chains   : std::map<char, Chain>                   (clé : id de chaîne, 1 char)
         └─ residues : std::map<pair<int,char>, Residue>   (clé : resSeq, code d'insertion)
             └─ atoms    : std::map<unsigned, Atom>        (clé : serial number)
```

- **System** : `model_container_`, et les annotations du fichier : `helix_container_`, `sheet_container_`, `ss_bonds_` (lignes SSBOND).
- **Model / Chain / Residue** : chacun garde une référence vers son parent (`system_`, `model_`, `chain_`) et son conteneur d'enfants. Le modèle a `model_number_`, la chaîne `chain_identifier_`, le résidu `residue_name_`, `residue_sequence_number_`, `insertion_code_` et `sse_`, un pointeur vers son élément de structure secondaire.
- **Atom** (`Molecular_atom`) : hérite d'un `Point_3`, donc **il contient x, y, z**. Il a aussi `residue_*`, `is_hetatm_`, `atom_serial_number_`, `atom_name_`, `alternate_location_`, `occupancy_`, `temperature_factor_`, `element_`, `charge_`.

**Un modèle** est un enregistrement `MODEL n … ENDMDL` du PDB (en mmCIF, `pdbx_PDB_model_num`). Une structure cristallographique n'en a qu'un (le n° 1). Une structure RMN en a souvent 10 à 20, et un PDB multi-modèles issu de dynamique moléculaire en a un par frame. **Chaque modèle contient sa propre copie complète** des chaînes, résidus et atomes, avec ses coordonnées. Rien n'est partagé entre modèles.

**Une chaîne est un ensemble de résidus portant le même identifiant de chaîne dans le fichier, rien de plus.** Ce n'est ni un squelette N–C ni un polymère : elle n'a aucune liaison, et elle peut contenir des résidus non polymères. La notion de polymère n'apparaît qu'avec la MCS (le builder relie les résidus, §1.4) et `Linear_polymer_representation` (`m_backbone_trace`, §1.7).

**Pourquoi des maps ?**

1. **Les clés sont les identifiants du fichier, et ils sont creux.** Les numéros de résidus peuvent commencer à −5, sauter (résidus non résolus) ou avoir des codes d'insertion (52, 52A, 52B, 53). Les serial numbers peuvent sauter aussi (les `TER` consomment un numéro dans le format PDB). La map permet `get_or_create_residue(ressn, icode)` pendant la lecture, et `has_residue(ressn, icode)` / `get_atom(serial)` ensuite.
2. **Le parcours est trié** : par numéro de résidu puis par code d'insertion (`' ' < 'A'`, donc 52 < 52A < 53), et par serial number pour les atomes.
3. **Les adresses sont stables.** Un nœud de `std::map` ne bouge jamais, ce qui garde valides `residue_*` dans chaque atome et `chain_`, `model_` dans les parents. Un `std::vector` invaliderait tout à la première réallocation.

Le prix à payer : pas d'accès « le i-ème résidu » en O(1), une mémoire dispersée, et l'ordre de la chaîne est celui de la numérotation, pas celui du fichier.

**Lecture d'un mmCIF** (`T_Molecular_system_loader`, via libcifpp) : pour chaque modèle, le loader parcourt d'abord les polymères (`s.polymers()`), puis les non-polymères (`s.non_polymers()`, l. 860), et range chacun dans la chaîne `get_or_create_chain(sbl_chain_id(chain_id))`. `sbl_chain_id` (l. 497-499) garde le premier caractère de l'identifiant mmCIF. Voir P1 et P2.

### 1.2 Les traits d'atome : FIT, FIAT, HIT, HIAT

C'est ce que désignent les suffixes partout dans la SBL. Ce sont des **classes de traits**, pas des atomes : elles définissent le type `Particle_type`, l'atome manipulé par le reste de la bibliothèque (package `Models/ParticleTraits`).

- **HIT** (*Hierarchical Info*) : l'atome **est** le `Molecular_system::Atom`. Il dépend donc du système chargé et remonte au résidu, à la chaîne, etc.
- **FIT** (*Flat Info*) : `T_Atom_with_flat_info`, une **copie autonome et sérialisable** de l'atome, avec ses propres champs : `m_atom_serial_number`, `m_atom_name`, `m_residue_name`, `m_chain_identifier`, `m_residue_sequence_number`, `m_insertion_code`, `m_x/m_y/m_z`, `m_occupancy`, `m_temperature_factor`, plus `m_is_fake`, `m_is_built`, `m_is_atom`.
- **…A…T** (FIAT, HIAT) : les mêmes, avec des *annotations* en plus (rayon, charge, type de champ de force…).

**Écrire le type d'un atome HIT :**

```cpp
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<> Atom_traits;   // "HIT"
typedef Atom_traits::Molecular_system                        Molecular_system;
typedef Atom_traits::Particle_type                           Atom;           // = Molecular_system::Atom
```

- HIT : `Particle_type` est `Molecular_system::Atom`, c'est-à-dire `SBL::CSB::Molecular_atom<System, Point_3>`.
- FIT : `SBL::Models::T_Atom_with_flat_info_traits<>`, dont le `Particle_type` est `SBL::Models::T_Atom_with_flat_info<FT>`.
- Les paramètres par défaut sont le noyau CGAL EPIC et `Default_system_items`.
- Dans `Molecular_covalent_structure_instantiations.hpp`, `SBL::CSB::Atom_HIT` est **le traits**, pas l'atome (P21).

**Usage réel :** toute la chaîne MCS → protéines n'est utilisée qu'avec HIT ou HIAT. Aucun `.cpp` n'instancie les loaders `_FIT` ou `_FIAT` (P9). FIT sert aux packages géométriques (Alpha_complex_of_molecular_model, Buried_surface_area, Alignment_engines…), dans 42 fichiers `.cpp`, contre 19 pour HIT.

### 1.3 `Particle_info` : l'étiquette d'un sommet de la MCS

`T_Particle_info_biomolecules` (package `Molecular_covalent_structure`), c'est ce qui est stocké sur chaque sommet du graphe :

```cpp
const Particle_type* atom = nullptr;  // nullptr, ou un atome du modèle 1 du Molecular_system
int res_id; char ins_code; std::string res_name; std::string atom_name; char chain_id;
```

Elle **identifie** l'atome (résidu, nom, chaîne) mais **ne contient pas ses coordonnées**.

**`atom` ne pointe pas forcément vers un atome du `Molecular_system`.** Le pointeur est rempli en deux temps :

1. **Le builder crée les particules à partir de gabarits de résidus** (nom de résidu → liste canonique d'atomes), avec seulement (chaîne, résidu, code d'insertion, nom d'atome). À ce stade, `atom = nullptr` et la position vaut −1 (particule « non plongée »).
2. **Ensuite, `make_covalent_structure_conformation_mapping`** (`Molecular_covalent_structure_loader.hpp`, l. 505-575) parcourt **les atomes du premier modèle**, triés par serial number. Il cherche chacun dans la MCS par (chaîne, résidu, code d'insertion, nom). S'il le trouve, il fixe `atom` (l. 541) et la position.

Résultat :

- les atomes du gabarit absents du fichier (hydrogènes d'une structure X, chaînes latérales manquantes) restent avec `atom == nullptr` et non plongés ;
- les atomes du fichier absents du gabarit sont ignorés par la MCS, sauf H3 ;
- `atom` pointe toujours vers le **modèle 1**, même pour un fichier RMN (P4) ;
- `atom` pointe dans un `Molecular_system` possédé par le loader (P6).

Pour les autres sources de MCS (MOL, BLN, Martini), le type de `Particle_info` est différent et il n'y a pas d'atome du tout.

### 1.4 `T_Molecular_covalent_structure` (MCS) : la topologie

**Le graphe des liaisons covalentes, sans géométrie.** Les sommets sont les atomes (les « particules »), et il y a une arête entre deux atomes si et seulement s'ils sont liés de façon covalente.

**Types de base**, utilisés par tous les membres :

- `Particle_rep` : un sommet du graphe. Le graphe est un `adjacency_list<vecS, …>`, donc c'est un entier `0 … N−1`, attribué dans l'ordre où le builder crée les particules.
- `Bond_rep` : une arête du graphe (`edge_descriptor` Boost).
- `Bond_angle_rep` = `boost::tuple<Bond_rep, Bond_rep>` : deux liaisons qui partagent un atome.
- `Torsion_angle_rep` = `boost::tuple<Bond_rep, Bond_rep, Bond_rep>` : trois liaisons. En chaîne (i–j, j–k, k–l), c'est un dièdre propre ; en étoile autour d'un atome central, un dièdre impropre (`get_canonical_rep`, l. 1200-1235).

**Membres :**

- **`m_graph`** : `boost::subgraph<adjacency_list<vecS, vecS, undirectedS, Particle_info, property<edge_index_t, int, Bond_type>>>`.
  - Chaque sommet porte une `Particle_info` (§1.3), chaque arête un `Bond_type` : `SIMPLE_BOND`, `DOUBLE_BOND` ou `TRIPLE_BOND`.
  - C'est un *subgraph* Boost : on peut en extraire des sous-graphes qui partagent les mêmes sommets (`get_sub_structure`, `get_chain`, `get_molecule`).

- **`m_particleInfo_to_particleRep`** : `std::map<Particle_info, Particle_rep, Less>`, la fonction « identité d'un atome → son sommet ».
  - `Less` compare (chain_id, res_id, ins_code, atom_name). Le nom de résidu ne fait **pas** partie de la clé.
  - Exemple : l'atome CA de l'alanine 12 de la chaîne A a pour `Particle_info` `{atom = &<atome du fichier>, res_id = 12, ins_code = ' ', res_name = "ALA", atom_name = "CA", chain_id = 'A'}`. Le premier et le dernier résidu d'une chaîne ont un nom préfixé (`"NALA"`, `"CALA"` ; `5` et `3` pour un acide nucléique). La map renvoie le sommet de cet atome, par exemple `37`.
  - On l'utilise via `find_particle(info)`, qui renvoie `(true, sommet)` ou `(false, …)`, et via le foncteur `Finder` : `Finder()(S, 'A', 12, ' ', "CA")`. `Finder` traduit aussi des alias de noms comme `XHH3 → HH3X`.

- **`m_particleRep_to_linearPosition`** : `std::vector<int>`, sommet → **position de l'atome dans la conformation** : x en `C[3·pos]`, y en `C[3·pos+1]`, z en `C[3·pos+2]`. C'est **le seul lien entre la MCS et les coordonnées**.
  - Toute particule naît avec la position −1 (« non plongée », `add_particle`, l. 1343).
  - La position n'est pas arbitraire : c'est le loader qui la fixe (`make_covalent_structure_conformation_mapping`, §1.3). **C'est le rang de l'atome parmi tous les atomes du modèle 1 du fichier, triés par serial number** (P5).
  - Il y a donc **deux numérotations** : le sommet (ordre de création par le builder, qui suit les gabarits de résidus) et la position (ordre du fichier). Les atomes du gabarit absents du fichier gardent −1.

- **`m_atomSerialNumber_to_particleRep`** : `std::map<int, Particle_rep>`, serial number → sommet. Le serial number est le numéro de l'atome **dans le fichier PDB ou mmCIF chargé** : colonnes 7-11 d'une ligne `ATOM`/`HETATM` en PDB, champ `_atom_site.id` en mmCIF. Il est rempli au même moment que la position (l. 540).

- **`m_improper_constraints`** : `std::vector<Torsion_angle_rep>`, les dièdres impropres (triplets de liaisons en étoile autour d'un atome central).
  - **Ce vecteur n'est jamais rempli** : `add_improper_constraint` (l. 1386-1396) construit le triplet et le renvoie, mais ne l'ajoute pas au vecteur, et rien ne l'appelle. `improper_angles_begin() == improper_angles_end()` est donc toujours vrai.
  - Depuis le 21 octobre 2026, l'énergie ne s'en sert plus : `Build_structure_parameters` crée les impropres directement depuis le champ de force, comme OpenMM (`for_each_improper`), et les range dans la MCS optimale (§1.5).

- **`m_build_types`** : `std::map<char, MCS_type>`, le type de chaque chaîne.
  - `MCS_type` est un `enum {BUILD_NONE, BUILD_PROTEIN, BUILD_NA}` (l. 45), avec les noms correspondants dans `MCS_type_str`.
  - Le builder biomolécules l'enregistre chaîne par chaîne avec `record_type` (`Molecular_covalent_structure_builder_biomolecules.hpp`, l. 117-128). Il ne regarde que le **premier résidu** de la chaîne : nom de 3 lettres → `BUILD_PROTEIN` ; 1 ou 2 lettres → `BUILD_NA` (ADN et ARN sont distingués plus tard, par le builder d'acides nucléiques). `BUILD_NONE` n'est jamais attribué.
  - `get_type(id)` lit le type d'une chaîne. `get_my_chain_type()` suppose que la MCS ne contient qu'une chaîne (assertion) : c'est ce qu'utilise le loader biomolécule pour décider entre protéine et acide nucléique.

**Les chaînes dans la MCS.** Une MCS peut contenir plusieurs chaînes : le loader en construit une seule par fichier, avec toutes ses chaînes.

- **Une chaîne n'est pas définie par le graphe, mais par l'étiquette `chain_id` des particules.** `get_chain(id, S)` (l. 1591-1602) prend tous les sommets dont `chain_id == id`, en fait une sous-MCS et y recopie le type de chaîne.
- **Ce n'est pas la même chose qu'une composante connexe** (`get_molecule`, `get_molecules`). Les deux coïncident souvent, parce que le builder ne lie que des résidus consécutifs d'une même chaîne. Mais une chaîne avec des résidus manquants a plusieurs composantes, et un pont disulfure entre deux chaînes en fusionne deux en une seule composante.
- La sous-MCS d'une chaîne ne garde que les arêtes entre ses propres sommets : les liaisons inter-chaînes disparaissent (P17).

**Ce qu'elle sait faire.** Répondre à `are_1_2/1_3/1_4`, parcourir les particules, liaisons, angles de valence et dièdres (avec un filtre « plongés seulement »), et donner `get_x(C, p)`, la coordonnée x de la particule p **dans une conformation C passée en argument**.

**Y a-t-il une géométrie dans la MCS ?** Non, elle ne stocke aucune coordonnée. Elle sait **où lire** chaque atome (un indice) mais pas **les valeurs**. On obtient des coordonnées de deux façons :

- `get_x(C, p)`, qui vaut `C[3·pos(p)]`, **avec une conformation passée en argument**. C'est la voie normale : une MCS, N conformations qui suivent la même disposition.
- `Particle_info::atom->x()` : les coordonnées **du fichier, modèle 1**, figées, qui ne bougent pas quand la conformation change. `To_PDB` s'en sert d'une façon bricolée (P8).

### 1.5 `T_Molecular_covalent_structure_optimal` : la topologie aplatie pour l'énergie

**Ce n'est pas une alternative à la MCS standard, c'est un dérivé.** C'est une copie aplatie, construite une fois à partir d'une MCS standard et d'un champ de force par `Build_structure_parameters` (`Molecular_potential_energy_structure_parameters_traits_optimal.hpp`). Seule l'énergie s'en sert : les programmes Amber et CHARMM, Real_value_function_minimizer, Landscape_explorer et les tests d'énergie.

En pratique, l'énergie utilise une classe dérivée définie dans le même fichier, `T_Molecular_covalent_structure_with_parameters`, qui ajoute à la structure optimale ses tables de paramètres (`m_parameters`, de type `T_Potential_energy_parameters_tables`) et ses paires de dièdres CMAP (`cmap_pairs_begin/end`). Chaque structure porte ainsi ses propres paramètres, aux indices qu'elle stocke. Il n'existe pas d'autre façon de construire une structure optimale (P23).

**Types de base :**

- `Particle_rep` : un `unsigned int`, qui est **directement la position de l'atome dans la conformation** : `get_particle_linearPosition(p)` renvoie `p`, et `get_x(C, p)` vaut `C[3p]`. Seules les particules plongées de la MCS standard sont copiées.
  - Ce n'est pas un raccourci, c'est la construction : le builder range chaque particule à l'indice de sa position dans la MCS standard (`C_opti.get_particles()[C.get_particle_linearPosition(*it)] = …`). La fonction, qui est donc l'identité, n'existe que pour que le code générique compile avec les deux MCS. Le code porte d'ailleurs un `// TODO: check`.
  - **Cela suppose que les positions de la MCS standard soient exactement `0 … n−1`**, avec n le nombre de particules plongées : le builder dimensionne ses vecteurs à n (`traits_optimal.hpp`, l. 115), puis les indexe par la position. Or la position est le rang de l'atome parmi tous les atomes du fichier (P5) : si le fichier contient un atome que la MCS ignore, les positions dépassent n−1 et le builder écrit hors de ses vecteurs. Le builder ne le vérifie pas. Les trois programmes `sbl-energy-*` s'en protègent par le contrôle B11 des notes d'énergie (nombre d'atomes = nombre de particules plongées) ; les autres utilisateurs (Landscape_explorer, minimiseurs) n'ont pas été vérifiés. C'est l'invariant I2 du complexe (§3.3) qui rendrait cette identité vraie par construction.
- `Bond_rep` : `struct {atom_1, atom_2, bond_type, parameter_index}`.
- `Bond_angle_rep` : `struct {atom_1, atom_2, atom_3, parameter_index}`.
- `Torsion_angle_rep` : `struct {atom_1, atom_2, atom_3, atom_4, number_of_periods, parameter_index}`, pour les dièdres propres comme pour les impropres.
- `parameter_index` désigne une entrée des tables de `T_Potential_energy_parameters_optimal` : les constantes du terme. Les trois structures ont un `operator<` lexicographique sur leurs atomes (celui de `Bond_rep` était faux jusqu'au 23 octobre 2026, B38 des notes d'énergie).
- Itérateurs : `Particles_iterator` est un `counting_iterator<int>` sur `0 … n−1` ; ceux des liaisons, angles, dièdres et impropres parcourent les vecteurs ci-dessous ; `Incident_bonds_iterator` parcourt une `std::list`.

**Membres :**

- **`m_particles_vec`** : `std::vector<Particle_info>`, indexé par la position. L'identité de chaque atome (§1.3), recopiée depuis la MCS standard, chaînes de caractères comprises. Elle ne sert pas dans les boucles d'énergie.

- **`m_non_bonded_parameters_index_vec`** : `std::vector<unsigned>`, pour chaque particule, l'indice de son type de champ de force. Il donne ses paramètres non liés (Lennard-Jones, charge).

- **`m_bonds_rep_vec`**, **`m_bond_angle_rep_vec`**, **`m_dihedral_angle_rep_vec`**, **`m_improper_angle_rep_vec`** : `std::vector` de `Bond_rep`, `Bond_angle_rep` et `Torsion_angle_rep`. Ce sont les listes que parcourent les termes liés de l'énergie, chacune en un passage linéaire.
  - Liaisons, angles et dièdres propres sont recopiés depuis la MCS standard.
  - Les impropres, eux, sont créés depuis le champ de force (`for_each_improper`, comme OpenMM), puisque la MCS standard n'en contient aucun (§1.4, P22).

- **`m_incident_bonds_rep_vec`** : `std::vector<std::list<Bond_rep>>`, pour chaque particule, ses liaisons, orientées pour que `atom_1` soit la particule. Rempli à partir de `m_bonds_rep_vec`. Le commentaire du code propose déjà d'en faire un vecteur.

- **`m_particles_to_bond`**, **`m_bonds_to_bond_angle`**, **`m_bonds_to_dihedral_angle`**, **`m_bonds_to_improper_angle`** : `std::unordered_map<std::size_t, …>`, des tables de recherche « atomes → tuple ».
  - La clé encode les positions des atomes : `((a1·n + a2)·n + a3)·n + a4` pour un dièdre. Elle est exacte jusqu'à 65 536 atomes pour les dièdres (B23 des notes d'énergie).
  - Elles servent à `get_bond_rep`, `get_bond_angle_rep` et `get_torsion_angle_rep`, qu'utilisent le visiteur φ/ψ de CMAP, `Molecular_cartesian_coordinates` et Landscape_explorer.

- **`m_particleInfo_to_particleRep`** : `std::map<Particle_info, Particle_rep, Less>`, info → position, comme dans la MCS standard.

- **`m_relations_begin`**, **`m_relation_partners`**, **`m_relation_masks`** : les relations 1-2, 1-3 et 1-4, rangées de façon compacte.
  - **Ce que contient la liste de p :** les positions de **toutes les particules q à une, deux ou trois liaisons de p**, pas seulement celles qui lui sont liées. q est 1-2 s'il est lié à p, 1-3 s'il est lié à un voisin de p, 1-4 s'il est à trois liaisons de p. Chaque partenaire n'apparaît qu'une fois, et la liste est triée. Elle occupe `m_relation_partners[m_relations_begin[p]]` à `m_relation_partners[m_relations_begin[p+1] − 1]`. Chaque paire est stockée deux fois, dans la liste de p et dans celle de q.
  - **Le masque** (`m_relation_masks`, un octet par entrée, donc par paire (p, q)) a un bit par relation : `RELATION_1_2 = 1`, `RELATION_1_3 = 2`, `RELATION_1_4 = 4`. Le builder parcourt depuis p **tous** les chemins de une, deux et trois liaisons, et met dans le masque de q le bit de chaque chemin qui y arrive. Une particule absente de la liste (masque 0) n'a aucune relation avec p : c'est une paire non liée normale.
  - **Exemple d'une chaîne, le butane C1–C2–C3–C4** (en ne gardant que les carbones). Un seul chemin mène de C1 à chaque autre carbone, donc un seul bit par masque. Liste de C1 : C2 (masque 1, une liaison), C3 (masque 2, deux liaisons), C4 (masque 4, trois liaisons).
  - **Exemple d'un cycle, le cyclopentane** : cinq carbones en anneau, C1–C2–C3–C4–C5–C1. Depuis C1, on peut atteindre C3 de deux façons, en tournant dans un sens ou dans l'autre :
    - par le côté court, C1–C2–C3 : deux liaisons, donc C3 est 1-3 de C1 ;
    - par le côté long, C1–C5–C4–C3 : trois liaisons, donc C3 est aussi 1-4 de C1.

    Le masque de C3 dans la liste de C1 vaut donc 2 | 4 = 6. C'est la même chose pour C4, atteint en deux liaisons par C5 et en trois par C2 et C3. C2 et C5 sont directement liés à C1 (masque 1) ; le chemin qui les rejoint par l'autre côté fait quatre liaisons et n'est pas compté. Liste de C1 : C2 (1), C3 (6), C4 (6), C5 (1).
  - **À quoi sert le masque :** aux termes non liés. `get_relations(p, q)` le renvoie, et `get_pair_relations` le lit une seule fois par paire. Dans Amber et CHARMM, les paires 1-2 et 1-3 sont exclues du Lennard-Jones et du Coulomb, et les paires 1-4 sont pondérées par les facteurs 1-4 du champ de force. La façon dont le code tranche quand une paire a les bits 1-3 et 1-4 (cas du cyclopentane) n'a pas été vérifiée ici.
  - `are_1_2`, `are_1_3` et `are_1_4` font une recherche dichotomique dans la liste de p, qui compte quelques dizaines d'entrées.
  - Cette table remplace depuis la correction B16 (notes d'énergie) trois matrices de bits n×n.

- **`m_molecules`** : `std::vector<unsigned>`, un représentant (la position d'un atome plongé) par composante connexe. Les composantes sans atome plongé sont ignorées (B29 des notes d'énergie).

- **`m_molecule`** : `std::vector<unsigned>` de taille n, pour chaque particule, le représentant de sa composante. `get_particles_in_molecule` le parcourt en entier à chaque appel.

**Ce qu'elle n'a pas, par rapport à la MCS standard :** pas de graphe Boost ni de sous-graphe (`get_sub_structure` et `get_molecule` sont commentés), pas de table sommet → position (le sommet *est* la position), pas de `m_build_types` ni de table des serial numbers. Elle n'est pas faite pour être modifiée après sa construction.

**Les deux classes partagent les noms d'itérateurs** (`particles_begin`, `bonds_begin`, `dihedral_angles_begin`…) et `get_x`, ce qui permet aux visiteurs d'énergie, écrits en templates, de fonctionner sur l'une ou l'autre. Elles n'ont pas pour autant la même interface.

### 1.6 Conformation : la géométrie seule

Package `Molecular_conformation`. Par défaut, c'est **`std::vector<FT>` de taille 3n** : `x0 y0 z0 x1 y1 z1 …`. Elle n'a ni nom, ni atome, ni topologie. On la manipule uniquement à travers `T_Conformation_traits<C>` : `build`, `dimension`, `begin/end`… Il existe d'autres modèles : `point_d`, `with_height` (une valeur scalaire attachée, pour les paysages d'énergie), `with_covalent_structure`.

**MCS et conformation sont donc deux moitiés à associer :** la MCS dit *qui est lié à qui* et *où lire chaque atome* dans le vecteur, la conformation donne les nombres. Une MCS peut servir pour N conformations : modèles NMR, frames, chemins RRT.

### 1.7 `T_Linear_polymer_representation` : une chaîne polymère

Classe de base générique (package `Linear_polymer_representation`). Elle regroupe **une chaîne du fichier, sa topologie et sa géométrie**, et fournit les itérateurs biologiques.

| Membre | Contenu |
|---|---|
| `m_chain` | `Chain&` : **référence** à la chaîne du `Molecular_system` (résidus, atomes) |
| `m_covalent_structure` | `MCS&` : **référence** à la MCS de la chaîne |
| `m_conformation` | `Conformation_type` **par valeur**, donc une copie des coordonnées |
| `m_atomId_to_particleRep` | serial → sommet |
| `m_first_residue`, `m_last_residue` | résidus N- et C-terminaux (ou 5′/3′) |
| `m_backbone_trace`, `m_backbone_trace_size` | `std::vector<std::string>` : noms des atomes du motif de squelette |
| `m_chain_id` (char), `m_chain_type` (string) | |
| `m_components`, `m_components_resids` | si la chaîne est coupée (résidus manquants), une MCS par composante connexe, avec leurs résidus bornes |
| `s_da_map` (static) | table « nom de dièdre → 4 noms d'atomes », fournie par la classe dérivée (§1.8) |

Elle sert à itérer sur les atomes, résidus, liaisons, angles et dièdres, le squelette et les composantes, et à faire de la géométrie (centre de masse, `get_x`…).

**`Chain` et MCS vivent en parallèle.** Ce sont deux descriptions des mêmes atomes :

- `m_chain` est la vue fichier : résidus dans l'ordre de la map, noms, B-factors, premier et dernier résidu, résidus bornes des composantes.
- `m_covalent_structure` avec `m_conformation` est la vue topologie et géométrie : liaisons, angles, dièdres, `get_x`.
- **Le pont est `m_atomId_to_particleRep`** (serial → sommet). Il est construit dans `build_model_to_covalent_structure_mapping()` (l. 2523-2531) en lisant `atom->atom_serial_number()` de chaque particule plongée. Voir P12.

**`m_backbone_trace`** contient les noms d'atomes du motif répété du squelette, fixés dans `init()` de la classe dérivée :

- protéine : `{"N", "CA", "C"}` ;
- acide nucléique : `{"P", "O5'", "C5'", "C4'", "C3'", "O3'"}`.

Il sert aux itérateurs de squelette, qui avancent dans les atomes du résidu en cherchant le nom suivant de façon cyclique (`(pos+1) % size`), et au repérage des dièdres de squelette par décalage (`da_backbone_offset_map`, par exemple `P_phi → -1` : le dièdre commence au C du résidu i−1).

### 1.8 `T_Polypeptide_chain_representation` et `T_Polynucleotide_chain_representation`

Ce sont des **dérivées de la précédente sans données en plus**. Elles ajoutent seulement le vocabulaire propre à chaque type de polymère :

- **Polypeptide** : `enum {P_phi, P_psi, P_omega}`, itérateurs `calphas`, `phi/psi/omega_angles`, `chi_angles`, `get_phi_angle(res)`…
- **Polynucleotide** : `enum {NT_alpha … NT_zeta, NT_pyr, NT_pur}`, itérateurs sur `P`, `C1'`, `C4'`, angles alpha…zeta, chi.

**Les enums sont les clés de `s_da_map`**, une table statique remplie dans `init()`, qui associe à chaque dièdre ses 4 noms d'atomes :

```cpp
{P_phi,   ("C","N","CA","C")},  {P_psi, ("N","CA","C","N")},  {P_omega, ("CA","C","N","CA")}
{NT_alpha, ("O3'","P","O5'","C5'")}, … , {NT_pyr, ("O4'","C1'","N1","C2")}, {NT_pur, ("O4'","C1'","N9","C4")}
```

Ils servent à trois endroits :

- `Dihedral_angle::has_type(enum)` compare les noms des 4 atomes du dièdre au tuple de la table, **par nom seulement** ;
- les filtres `Is_Phi_angle`, `Is_Psi_angle`, `Is_Omega_angle` (et `Is_Alpha_angle`) : `phi_angles_begin()` est un `filter_iterator` sur **tous** les dièdres de la MCS ;
- `Is_Chosen_angle(enum)`, d'où `chosen_angles_begin(P_phi)`.

`NT_pyr` et `NT_pur` sont l'angle chi des pyrimidines et des purines.

### 1.9 `T_Protein_representation` et `T_Nucleic_acid_representation`

Ce sont de simples **conteneurs de chaînes** :

```cpp
std::unordered_map<char, Polypeptide_chain> m_chains;   // ou Polynucleotide_chain
std::string m_name;
```

plus `create_chain(id, Chain&, MCS&, Conformation)` et des itérateurs `chains_begin/end`. Elles ne contiennent rien au niveau du complexe : pas de MCS globale, pas de conformation globale, pas de modèles.

**Pourquoi des `char` comme clés de chaîne ?** C'est un héritage du format PDB, où l'identifiant de chaîne est une seule colonne (la 22). Toute la pile vient d'ESBTL, conçu pour ce format : `Molecular_model`, `Particle_info::chain_id`, `m_build_types`, `m_chain_id`, les maps de Protein et NA. En mmCIF, les identifiants sont des chaînes de caractères, que le loader tronque (P1, P20).

### 1.10 Builders et loaders (aucune donnée, que des procédés)

- **Builders de MCS** : `…_builder_for_proteins` et `…_for_nucleic_acids` dérivent d'un builder générique. `…_for_biomolecules` combine les deux (le « diamant » de la doc utilisateur) et choisit protéine ou acide nucléique selon la longueur du nom de résidu : 3 lettres pour un acide aminé, 1 ou 2 pour un nucléotide.
- **`T_Molecular_covalent_structure_loader`** : charge le `Molecular_system` et construit **une MCS globale par fichier**, à partir du premier modèle.
- **`T_Protein_representation_loader`**, **`T_Nucleic_acid_representation_loader`**, **`T_Biomolecule_representation_loader`** : découpent cette MCS globale en MCS par chaîne et créent les représentations.

### 1.11 Autres représentations de molécules dans la SBL

Les sections 1.1 à 1.10 suivent la chaîne « fichier → MCS → protéines ». D'autres représentations existent ailleurs dans la SBL, regroupées ici par rôle.

#### A. Variantes du `Molecular_system`

- **`Molecular_chain_with_SSE`, `Molecular_residue_with_SSE`** (ESBTL, `molecular_system_with_SSE.h`) : la même hiérarchie, avec la structure secondaire attachée aux résidus et aux chaînes.
- **`Molecular_atom_with_annotations`** : un atome du système avec des annotations en plus (rayon, nom annoté…).
- **`Molecular_SS_bond`** et **`Molecular_secondary_structure_element`** : les ponts disulfure et les hélices et feuillets lus dans le fichier. La SSE a un `System*`, un type (`HELIX`, `SHEET`), une classe d'hélice et le sens des brins.
- **`Coarse_atom` / `Coarse_residue`** (`coarse_grain.h`) : un gros grain construit sur la hiérarchie. Un `Coarse_atom` est un `Point` avec `index_` et `residue_*`. Un `Coarse_residue` dérive de `Residue` et ajoute `coarse_atoms_container`.

#### B. Autres modèles d'atome (traits de particule)

En plus de FIT, FIAT, HIT et HIAT (§1.2) :

- **Pseudo-atomes** (`Pseudo_atom_per_residue_spec_with_flat_info[_and_annotations]`) : du gros grain par résidu, à plat. Champs : `m_index`, `m_instance_index`, `m_x/y/z`, `m_residue_name`, `m_chain_identifier`, `m_is_hetatm`, `m_is_fake`, `m_is_built`.
- **`T_Geometric_particle_traits`** : la particule n'est **qu'une boule ou un point** du noyau CGAL, sans aucune information biologique. C'est ce qu'utilisent les packages géométriques (union de boules, alpha-complexes) quand on charge un fichier de sphères (`Spheres_3_file_loader`).
- **`T_Particle_with_system_label`** : enveloppe n'importe quelle particule et lui ajoute **une étiquette de partenaire** : `m_label`, `m_is_partner`, `m_is_mediator`.

#### C. Partenaires et labels : le complexe vu par les interfaces

C'est la notion de « complexe » la plus proche de ce qu'on veut, et elle existe déjà, du côté géométrique.

- **`MolecularSystemLabelsTraits`** : des traits qui définissent **les partenaires d'un complexe**. `Chain_label_traits` découpe par chaîne, `AB_label_traits` en A/B, `IG_label_traits` et `IGAg_label_traits` découpent anticorps et antigène (8 labels hiérarchiques, dont 5 primitifs). Il y a aussi `Domain_label_traits`, `Water_label_traits`, `No_label_traits`, `Extra_label_traits`. Le découpage se fait en trois catégories : *partners*, *mediators* (par exemple l'eau à l'interface) et *extras*.
- **`T_Primitive_labels_loader`** : charge la spécification « tel ensemble de chaînes = tel partenaire ». Membres : `m_partner_classifier`, `m_mediator_classifier`, `m_extra_classifier`.
- **`Molecular_interfaces`** : `T_Bicolor_interface_data_structure` (interface entre 2 partenaires) et `Tricolor` / `Mediated` (avec médiateurs). Ce sont des ensembles d'arêtes de l'alpha-complexe, regroupés en composantes connexes, plus `m_particles`.

#### D. Topologie : autres MCS et sources de MCS

- **`T_Molecular_covalent_structure_loader_from_MOL`** : construit des MCS **depuis des fichiers MOL**, donc pour de petites molécules et des ligands. Membres : `m_structures` (vecteur de MCS) et `m_info_builder`. C'est la seule voie actuelle pour les ligands.
- **`T_Molecular_covalent_structure_builder_for_protein_martini`** et **`T_Conformation_builder_for_Martini`** : MCS et conformation gros grain Martini.
- **`T_Molecular_covalent_structure_compressor`** / `T_Protein_molecular_covalent_structure_compressor` (Cycle_basis_finder) : compresse le graphe de la MCS, par exemple en contractant les cycles.
- **`T_Molecular_covalent_structure_constraints_for_proteins`** : les contraintes (impropres, planéités) propres aux protéines.

#### E. Géométrie : autres formes de conformation

- **`T_Conformation_with_covalent_structure`** : `{ ConformationBase conformation; CovalentStructure* covalent_structure; }`. C'est **la seule paire (conformation, MCS) déjà regroupée dans un même objet** dans la SBL.
- **`T_Conformation_with_height`** et `T_Conformation_with_implicit_height` : une conformation avec une valeur scalaire attachée (l'énergie), pour les paysages.
- **Coordonnées internes** : `T_Molecular_primitive_internal_coordinates` passe du cartésien aux coordonnées internes (longueurs, angles, dièdres), `T_Molecular_cartesian_coordinates` fait l'inverse (SN-NeRF). Ce sont des calculateurs paramétrés par (conformation, MCS), pas des conteneurs.
- **Points en dimension d** (`Points_d_file_loader`) et **trajectoires** (`XTC_file_loader`) : des ensembles de conformations brutes.

#### F. Ensembles de conformations

- **`Transition_graph_traits`** : un graphe dont les sommets sont des conformations (minima, cols, échantillons), avec `is_sample`, `type` et `weight`. C'est la structure des paysages d'énergie (Landscape_explorer, Wang_Landau, Morse).
- **`T_Conformational_ensemble_*`** : des workflows d'analyse et de comparaison d'ensembles (MST, distances deux à deux, diversité).

#### G. Représentations ad hoc propres à un package

Ce sont des structures « protéine » écrites localement, en parallèle de Protein_representation :

- **`Protein_backbone_state`** (Loop_sampling) : un état complet de squelette, **autonome et à plat**. Il contient `m_residues` (vecteur de `Residue_id` : chain_id, résidu, code d'insertion, nom), `m_atoms` (vecteur de `PDB_atom_record` : point, nom, élément, rayon, chaîne, hetatm, eau…), `m_backbone_atom_indices` (N, CA, C par résidu), `m_chain_order` et `m_reconstruction_parameters` (géométrie du O et du CB). Il ne dépend ni de MCS ni de Molecular_system.
- **`T_Loop`** (Loop_sampling) : une boucle extraite d'un PDB et les échantillonneurs qui travaillent dessus.
- **`T_Structure`, `T_Structure_for_kpax`, `T_Structure_for_apurva`** (Molecular_distances_flexible, Structural_motifs) : des résidus pour l'alignement. Chaque résidu a `m_res*`, `m_x/y/z` (un atome représentatif), `m_sse_type`, des segments canonisés et des atomes virtuels.
- **`T_Chains_residues_contiguous_indexer`** (Alignment_engines) : renumérote les résidus de façon contiguë par chaîne. Membres : `m_residmm_to_contig_index`, `m_resseqnum_min/max`, `m_sequences`.
- **`T_Chains_to_domains_converter`** (Cradle_dynamics) : découpe une chaîne en domaines rigides. Membres : `m_label_of_atom`, `m_domains` (le mouvement rigide et les boules de collision de chaque domaine).

### 1.12 Conséquences pour un futur complexe biomoléculaire

- **Les coordonnées existent en trois exemplaires** : dans les `Atom` du `Molecular_system`, dans les conformations du loader, et dans la copie `m_conformation` de chaque chaîne. Elles ne sont pas synchronisées.
- **La paire (MCS, conformation) est déjà l'abstraction « moléculaire »** utilisée par l'énergie (`Molecular_potential_energy`) et la planification. Les classes Protein et Polypeptide sont une couche « biologique » posée par-dessus, mais construite chaîne par chaîne.
- **Les identifiants de chaîne sont des `char` partout** : `Molecular_model`, `Particle_info`, `m_build_types`, `m_chain_id`, les maps de Protein et NA. Passer aux identifiants mmCIF de plusieurs caractères touche toutes ces couches, pas seulement le complexe.
- **La notion de partenaire existe déjà** (labels et interfaces, §1.11 C), mais seulement au niveau des particules géométriques. Un complexe devrait pouvoir **produire ces labels**, par exemple un label par chaîne ou par entité, au lieu de les recalculer depuis le fichier.
- **Les ligands ont une voie (MOL), séparée du PDB.** Le complexe est l'endroit naturel où réunir les MCS des polymères et celles des petites molécules.
- **`T_Conformation_with_covalent_structure` est l'embryon de la paire (MCS, conformation).** Il faut le réutiliser ou le remplacer, pas en écrire une troisième version.
- **Il y a au moins trois représentations de protéine indépendantes** : `Protein_representation`, `Protein_backbone_state` et `T_Structure_for_kpax`. Stabiliser le complexe, c'est aussi décider lesquelles se construisent à partir de lui.

## 2. Problèmes trouvés

Tous ces problèmes ont été trouvés **en lisant le code** ; aucun n'a été reproduit à l'exécution. Le statut distingue ce qui se lit directement dans le code de ce qui reste une hypothèse.

### 2.1 Lecture du fichier (`Molecular_system`, loader mmCIF)

- **P1. Identifiants de chaîne tronqués au premier caractère.** `sbl_chain_id` (`Molecular_system_loader.hpp`, l. 497-499) garde `chain_id[0]`. Dans un gros complexe (ribosome, capside, plus de 62 chaînes), `"AA"` et `"AB"` deviennent toutes les deux `'A'` et **fusionnent dans la même chaîne sans aucun message**. *Lu dans le code.*
- **P2. Les non-polymères sont rangés dans la chaîne de même identifiant.** Les ligands et l'eau (`s.non_polymers()`, l. 860-873) vont dans `get_or_create_chain(sbl_chain_id(chain_id))`. Avec les identifiants `auth` (le défaut), c'est l'identifiant de la chaîne protéique voisine : ligands et eaux se mélangent alors à ses résidus. Par défaut, les HETATM et l'eau ne sont pas chargés, ce qui masque le problème. *Lu dans le code.*
- **P3. Copier un `Molecular_system` donne une copie incohérente.** Les constructeurs de copie sont implicites, donc les références vers les parents (`system_`, `model_`, `chain_`) et les pointeurs `residue_` de la copie désignent encore l'original. Les loaders s'en protègent en gardant des `std::shared_ptr<Molecular_system>`. *Lu dans le code.*

- **P27. Les itérateurs de résidus d'une chaîne ne vont que vers l'avant : `std::prev(chain.residues_end())` plante.** `Residues_iterator_from_chain` (`Molecular_system/include/SBL/CSB/iterators.h`, l. 92-96) est déclaré `boost::forward_traversal_tag`, sans `decrement()`, alors qu'il parcourt un `std::map` (`Residue_container`, `Molecular_chain.h`, l. 27), qui sait reculer. `std::prev` sur un itérateur *forward* est un comportement indéfini : libstdc++ avance au-delà de `end()`, puis segfault en lisant le nom du résidu. Les `residues_begin()/end()` des chaînes de `Linear_polymer_representation` renvoient ces itérateurs. Contournement : parcourir vers l'avant jusqu'au dernier résidu (`example_biomolecular_complex.cpp`). Correction possible : ajouter `void decrement(){--res_it;}` et passer au tag `bidirectional_traversal_tag`, de même pour les autres itérateurs de `iterators.h`. *Reproduit le 9 novembre 2026 sur 1igt (chaîne A).*

### 2.2 Construction de la MCS

- **P4. La MCS et les pointeurs `atom` ne viennent que du modèle 1.** `Molecular_covalent_structure_loader.hpp`, l. 615 (`models().begin()`) et l. 541. Pour un fichier RMN, la topologie et `Particle_info::atom` viennent du premier modèle. *Lu dans le code.*
- **P5. La disposition des conformations dépend du fichier, avec des trous.** La position d'une particule est le rang de son atome parmi **tous** les atomes du modèle 1 triés par serial number, y compris ceux que la MCS ignore (seul H3 est rattrapé). Une conformation doit donc contenir tous les atomes du fichier dans cet ordre, même ceux qui n'ont pas de sommet. *Lu dans le code.*
- **P6. `Particle_info::atom` peut être nul ou pendant.** Il est nul pour les atomes du gabarit absents du fichier. Il devient pendant si le loader, qui possède le `Molecular_system`, est détruit avant la MCS. *Lu dans le code.*
- **P7. `get_sub_structure` remplit mal les tables de la sous-MCS.** L. 1566 : `S.m_particleInfo_to_particleRep[this->m_graph[it->second]]` utilise `operator[]` pour **chaque** serial number de la MCS globale. Pour les atomes des autres chaînes, cela insère une entrée qui pointe vers le sommet 0. Conséquences attendues : dans une MCS de chaîne, `find_particle` sur un atome d'une autre chaîne répond `(true, 0)` au lieu de `false`, et `m_atomSerialNumber_to_particleRep` envoie les serials des autres chaînes sur le sommet 0. *Lu dans le code, non reproduit.*
- **P8. `To_PDB` écrit dans les atomes du fichier.** `Particle_info_biomolecules.hpp`, l. 236-256 : pour imprimer une conformation, il copie ses coordonnées dans `atom->x()` par `const_cast`, imprime, puis restaure. Cela plante si `atom` est nul et n'est pas sûr en multithread. *Lu dans le code.*
- **P9. Les loaders FIT et FIAT ne compilent probablement pas.** Le loader fait `.atom = it->second` avec un `Molecular_system::Atom*`, alors que pour FIT `atom` est un `T_Atom_with_flat_info*`. Les typedefs `MCS_loader_biomols_FIT`, `Biomolecule_loader_FIT`… existent mais aucun `.cpp` ne les instancie. *Hypothèse, à vérifier en compilant.*
- **P22. La MCS ne contient jamais aucun dièdre impropre.** `add_improper_constraint` (`Molecular_covalent_structure.hpp`, l. 1386-1396) construit le triplet de liaisons et le renvoie, mais ne l'ajoute pas à `m_improper_constraints`, et rien, dans Core ou Applications, ne l'appelle. `improper_angles_begin() == improper_angles_end()` est donc toujours vrai : `T_Improper_angles_visitor` ne visite rien, et `T_Molecular_primitive_internal_coordinates` (l. 347 et 397) ne trouve aucun impropre. L'énergie n'est plus touchée depuis le 21 octobre 2026 : `Build_structure_parameters` crée les impropres directement depuis le champ de force, comme OpenMM, sans passer par la MCS. Il reste à décider s'il faut réparer `add_improper_constraint` ou supprimer `m_improper_constraints`. *Lu dans le code* ; le 16 octobre, le test de non-régression fixait aussi à 0 le nombre d'impropres que visite `T_Improper_angles_visitor` sur ala5.
- **P23. Il n'existe pas de convertisseur MCS → MCS optimale dans le package `Molecular_covalent_structure`.** La seule construction d'une `T_Molecular_covalent_structure_optimal` est `Build_structure_parameters`, dans `T_Molecular_potential_energy_structure_parameters_traits_optimal` (package `Molecular_potential_energy`, `Molecular_potential_energy_structure_parameters_traits_optimal.hpp`, l. 100 et suivantes). Cette fonction mélange deux choses :
  - **la conversion topologique**, qui ne dépend d'aucun champ de force : positions, identités (`m_particles_vec`, table info → position), liaisons, angles, dièdres propres, liaisons incidentes, relations 1-2, 1-3 et 1-4, composantes connexes ;
  - **le typage par le champ de force** : type et classe de chaque atome, `parameter_index` de chaque tuple, création des impropres et des paires CMAP, tables de Lennard-Jones.

  Conséquences : on ne peut pas obtenir une structure optimale sans charger un champ de force ; la classe est déclarée dans `Molecular_covalent_structure` mais ne se construit que depuis `Molecular_potential_energy` ; et les autres packages qui veulent une topologie à plat (coordonnées internes, Loop_sampling, alignement, un futur complexe) ne peuvent pas la réutiliser, d'où les copies ad hoc du §1.11 G. Proposition : un convertisseur dans `Molecular_covalent_structure` (constructeur ou foncteur « MCS → optimale ») pour la partie topologique, et un `Build_structure_parameters` réduit au typage, appelé ensuite. *Lu dans le code.*
- **P24. En atomes lourds (`--coarse-level 1`), tous les ponts disulfure disparaissent.** `add_ss_bonds` (`Molecular_covalent_structure_loader.hpp`, l. 467 et suivantes) supprime le HG de chaque cystéine, puis passe au pont suivant si l'un des deux HG manque (`if (!hg1.first || !hg2.first) continue;`, « the disulfide bond has already been created »). Sans hydrogènes, la MCS n'a aucune particule HG : l'arête SG–SG n'est jamais ajoutée. Lysozyme (`2lyz-fixed.pdb`, 4 SSBOND) : 4 ponts par défaut ou avec `--hydrogens`, 0 avec `--coarse-level 1`. Correction possible : tester si les deux SG sont déjà liés, au lieu de tester la présence des HG. L'énergie tout-atome n'est pas touchée (elle charge les hydrogènes). *Reproduit le 29 octobre 2026 avec sbl-biomolecular-complex-info.*
- **P25. Les ponts disulfure ne viennent que des enregistrements SSBOND / `struct_conn`.** Sans eux (fichiers préparés, sorties de dynamique), les ponts manquent sans avertissement : cystéines typées CYS sans HG, SG à 2 Å en paire non liée. Lysozyme sans SSBOND, Amber : 20 712 → 23 616 kcal/mol. `--ss-bonds-search` (désactivé par défaut) ne cherche que les SG à moins de 2,1 Å et rate le pont 76–94 (2,11 Å). *Mesuré le 29 octobre 2026.*
- **P26. `--load-models` n'a aucun effet sur un `.pdb` lu par ESBTL (le parseur par défaut).** `T_Unified_molecular_system_loader` passe le numéro de modèle à `set_model_number`, mais `m_model_number` (`ESBTL_molecular_system_loader.hpp`, l. 404) n'est jamais lu : tous les modèles sont chargés. Avec `--use-cifpp`, la sélection marche. `ala5-dimer-Y-as-X-two-models.pdb --load-models 2` : 2 modèles avec ESBTL, 1 avec libcifpp. *Reproduit le 29 octobre 2026.*

### 2.3 Représentations de chaînes (`Linear_polymer_representation`)

- **P10. La conformation est copiée par valeur dans chaque chaîne.** `m_conformation` (l. 230). Avec les atomes du `Molecular_system` et les conformations du loader, les coordonnées existent en trois exemplaires non synchronisés. *Lu dans le code.*
- **P11. Le constructeur de copie de `Dihedral_angle` recopie mal ses atomes.** L. 905 : `get<1>` est recopié deux fois, donc un dièdre copié devient (a, b, b, d) au lieu de (a, b, c, d). `get_dihedral_angle()` devrait alors échouer sur `get_bond_rep(b, b)` (assertion). *Lu dans le code, non reproduit.*
- **P12. Le pont `Chain` ↔ MCS peut ne pas correspondre pour un fichier RMN.** Le loader biomolécule passe la `Chain` du **dernier** modèle, alors que `m_atomId_to_particleRep` est construit à partir des `atom` du **premier**. Si les serial numbers diffèrent d'un modèle à l'autre, les recherches par serial échouent. *Hypothèse, à vérifier sur un fichier RMN.*

### 2.4 Loader `T_Biomolecule_representation_loader`

- **P13. Une `Protein_representation` par chaîne protéique.** Le `push_back(new Protein_representation())` est dans la boucle sur les chaînes (l. 345-351). Un tétramère donne 4 « protéines » d'une chaîne chacune, alors que `T_Protein_representation` est un conteneur de chaînes. Idem pour les acides nucléiques (l. 353-359). *Lu dans le code.*
- **P14. Seul le dernier modèle est exposé.** L. 338 (`models().rbegin()`). Les conformations des autres modèles sont construites et stockées, mais rien ne permet d'y accéder. *Lu dans le code.*
- **P15. Les `Nucleic_acid_representation` ne sont jamais libérées.** Le destructeur (l. 144-186) libère MCS, conformations et protéines, pas les acides nucléiques. *Lu dans le code.*
- **P16. Les chaînes qui ne sont ni protéine ni acide nucléique disparaissent sans message** (l. 343-360). *Lu dans le code.*
- **P17. Les liaisons inter-chaînes sont perdues.** Chaque chaîne reçoit la sous-MCS de sa chaîne (`get_chain`, l. 321) : les ponts disulfure entre chaînes et les liaisons covalentes protéine–ligand ou protéine–acide nucléique n'apparaissent dans aucune représentation. *Lu dans le code.*
- **P18. La conformation d'une chaîne peut être décalée par rapport à sa sous-MCS.** La conformation est construite à partir de **tous** les atomes de la chaîne (l. 325-333), dans l'ordre de la map (résidu, puis serial). Les positions de la sous-MCS, elles, sont recompactées sur les seuls atomes plongés (`get_sub_structure`). Si un atome de la chaîne n'a pas de sommet et précède d'autres atomes, toutes les coordonnées suivantes sont décalées de 3. *Lu dans le code, à vérifier sur un cas réel* (un atome hors gabarit au milieu d'une chaîne). **Confirmé le 29 octobre 2026** dans `T_Protein_representation_loader` : ala5 avec un hydrogène du résidu 3 renommé `HXX` → 39 particules sur 52 avec des coordonnées fausses, sans message. Aucun décalage sur 1vfb, 1bbi, 5i9f, ala5, 2lyz. Absent de `T_Biomolecular_complex` (coordonnées prises sur l'atome de chaque particule).
- **P19. Divers.** La synchronisation des indices `ms_i` / `mcs_i` (l. 272 et suivantes) repose sur deux vecteurs de validité qu'on suppose de même taille, sans le vérifier (TODO dans le code). `check_options` et `get_output_prefix` sont vides. `statistics` ne couvre que les protéines. *Lu dans le code.*

### 2.5 Nommage et types

- **P20. `char` comme identifiant de chaîne dans toute la pile** : `Molecular_model`, `Particle_info::chain_id`, `m_build_types`, `m_chain_id`, les maps de Protein et NA. C'est la cause profonde de P1.
- **P21. `SBL::CSB::Atom_HIT` désigne le traits, pas l'atome** (`Molecular_covalent_structure_instantiations.hpp`). Le nom induit en erreur.

## 3. Proposition : les variables d'un `T_Biomolecular_complex`

Ce qui suit est une proposition, pas une décision.

### 3.1 Principe

**Une seule numérotation des atomes pour tout le complexe**, partagée par la topologie et par toutes les conformations. L'atome i est le sommet de position i dans la MCS et le triplet `3i, 3i+1, 3i+2` de chaque conformation. Résidus, chaînes, entités et groupes sont des **plages ou des ensembles d'indices** sur cette numérotation. **Les coordonnées n'existent que dans les conformations.**

C'est déjà, à peu près, le choix de `Protein_backbone_state` (§1.11 G) : des tables à plat de résidus et d'atomes, indexées. Le complexe le généralise à toute molécule et y ajoute la topologie.

### 3.2 Variables

```cpp
template <class MolecularCovalentStructure, class ConformationType>
class T_Biomolecular_complex {
  // Identité
  std::string m_name;                                 // "1ake", ou le nom du fichier

  // Tables d'identité, à plat
  std::vector<Atom_record>    m_atoms;                // atome i = position i dans la MCS et dans chaque conformation
  std::vector<Residue_record> m_residues;
  std::vector<Chain_record>   m_chains;               // instances (asym_id)
  std::vector<Entity_record>  m_entities;             // molécules distinctes (entity mmCIF)

  // Topologie
  MolecularCovalentStructure  m_covalent_structure;   // globale : liaisons inter-chaînes et ligands compris
  std::vector<Missing_atom>   m_missing_atoms;        // atomes du gabarit absents du fichier : (résidu, nom)

  // Géométrie
  std::vector<ConformationType>    m_conformations;   // chacune de dimension 3 * m_atoms.size()
  std::vector<Conformation_source> m_sources;         // en parallèle : fichier, numéro de modèle, frame

  // Regroupements
  std::map<std::string, std::vector<std::size_t>> m_groups;   // ensembles nommés de chaînes : partenaires
};
```

Les enregistrements :

```cpp
struct Atom_record {
  std::string name;                // "CA"
  std::string element;             // "C"
  std::size_t residue;             // indice dans m_residues
  int         serial_number;       // celui du fichier, pour l'écriture et le diagnostic
  char        alternate_location;  // l'altloc retenu au chargement
  double      occupancy;
  double      b_factor;
  int         formal_charge;
  bool        is_hetatm;
};

struct Residue_record {
  std::string name;                // "HIS", ou le nom résolu ("HIE")
  int         seq_number;          // auth_seq_id
  char        insertion_code;
  int         label_seq_id;        // rang dans la séquence de l'entité ; -1 pour un non-polymère
  std::size_t chain;               // indice dans m_chains
  std::size_t first_atom, end_atom;          // plage [first, end) dans m_atoms
  SSE_type    sse;                 // hélice, feuillet, boucle
};

struct Chain_record {
  std::string auth_id;             // "A", "AA"…
  std::string label_id;            // label_asym_id
  std::size_t entity;              // indice dans m_entities
  Chain_type  type;                // protéine, ADN, ARN, ligand, eau, ion, autre
  std::size_t first_residue, end_residue;
  std::size_t first_atom, end_atom;
};

struct Entity_record {
  Entity_type type;                // polypeptide, polyribonucléotide, polydésoxyribonucléotide, non-polymère, eau…
  std::string sequence;            // séquence complète (entity_poly), résidus non résolus compris
  std::string description;         // pdbx_description
  std::vector<std::size_t> chains; // les copies de cette molécule dans le complexe
};
```

Pourquoi ces choix :

- **Chaînes et entités séparées.** C'est le modèle mmCIF : une entité est une molécule (une séquence), une chaîne en est une copie. Cela dit directement qu'un complexe est un homotrimère (une entité, trois chaînes), ce dont on a besoin pour AcrB par exemple. Cela donne aussi la séquence complète, résidus non résolus compris, que `Molecular_system` ne garde pas.
- **Identifiants en `std::string`**, `auth` et `label` tous les deux. Cela règle P1 et P20 au niveau du complexe.
- **Des plages plutôt que des pointeurs.** Les atomes sont ordonnés chaîne → résidu → atome, donc une chaîne ou un résidu est une plage `[first, end)`. Le complexe peut être copié ou déplacé sans rien invalider (contrairement à P3 et P6).
- **`m_missing_atoms`** garde ce que le gabarit attendait et que le fichier n'a pas. La MCS ne contient que des atomes présents, donc toutes ses positions sont contiguës (contrairement à P5), et les outils qui complètent une structure (Loop_sampling, reconstruction de chaînes latérales) savent ce qui manque.
- **`m_sources`** dit d'où vient chaque conformation (modèle RMN, fichier, frame de trajectoire, chemin RRT).
- **`m_groups`** définit les partenaires (`"antibody" → {H, L}`, `"antigen" → {A}`). Le complexe peut en déduire les labels qu'attendent `MolecularSystemLabelsTraits` et `Molecular_interfaces` (§1.11 C).

### 3.3 Invariants

| | Invariant |
|---|---|
| I1 | Les atomes sont ordonnés chaîne → résidu → atome. Résidus et chaînes sont des plages contiguës. |
| I2 | Les positions de la MCS sont exactement `0 … n−1`, avec n = `m_atoms.size()`. Pas de particule non plongée. |
| I3 | Chaque conformation est de dimension 3n. Toutes les conformations partagent tout le reste. |
| I4 | Le complexe est autonome : aucun pointeur vers un `Molecular_system` ou vers un loader. |
| I5 | Les identifiants de chaîne sont des `std::string`. |

### 3.4 Ce qui n'y est pas, volontairement

- **Les MCS et conformations par chaîne** : ce sont des vues, calculées à partir des plages.
- **Les `Protein_representation` et `Nucleic_acid_representation`** : elles se construisent à la demande à partir d'un complexe, d'une liste de chaînes et d'un indice de conformation. Dans un premier temps, pour ne pas toucher `Linear_polymer_representation`, on peut les construire comme aujourd'hui (sous-MCS et copie de conformation), mais comme caches dérivés du complexe.
- **Une « conformation active »** : je retire cette idée de ma première proposition. Un indice courant stocké dans la structure est un état caché ; il vaut mieux que chaque vue ou calcul reçoive explicitement la conformation qu'il utilise.
- **Les paramètres de champ de force, les rayons, les annotations** : ils appartiennent aux consommateurs (traits de paramètres de `Molecular_potential_energy`, annotateurs). Ils s'indexent par l'indice d'atome, qui devient la clé commune.
- **Les contacts, interfaces, alpha-complexes** : ils se calculent à partir du complexe.
- **Le `Molecular_system`** : il ne sert plus qu'au chargement. Tant que la MCS a besoin de `Particle_info::atom` (par exemple pour `To_PDB`), le complexe peut en garder un `std::shared_ptr<const Molecular_system>`, mais l'objectif est de s'en passer.
- **Des tables de recherche** (`(chaîne, resSeq, icode) → résidu`, `(résidu, nom) → atome`) : ce sont des caches reconstruits à partir des tables, pas des données.

### 3.5 Choix ouverts

- **Unité asymétrique ou assemblage biologique.** Je propose que le complexe soit, par défaut, le contenu du fichier (l'unité asymétrique). Générer l'assemblage biologique (`pdbx_struct_assembly`) ajoute des atomes, donc change la topologie : ce serait une fonction qui produit un nouveau complexe, pas une conformation de plus.
- **Atomes manquants.** Les exclure de la MCS (ma proposition, avec `m_missing_atoms`) ou les garder comme particules non plongées comme aujourd'hui. Les exclure simplifie tout le reste, mais les builders qui complètent une structure devront ajouter les particules eux-mêmes.
- **Plusieurs fichiers de même topologie** (les conformations d'AcrB, un chemin RRT) : un seul complexe avec K conformations, après vérification que les tables d'atomes sont identiques (mêmes noms, même ordre). Sinon, K complexes.
- **Altlocs.** Un seul atome par site, choisi au chargement comme aujourd'hui. En faire des conformations alternatives ne marche pas en général, car les altlocs ne portent pas sur les mêmes résidus.
- **À plus long terme, `Particle_info` réduit à un indice d'atome.** La MCS n'aurait plus ni chaînes de caractères, ni `char`, ni pointeur : l'identité de l'atome serait dans `m_atoms`. C'est le changement qui règle P20 jusqu'au bout, mais il touche tous les builders.
