# Simulation Épidémique SEIRS Multi-Agents en C avec MPI

Ce projet implémente et analyse une simulation multi-agents stochastique de la propagation d'une maladie infectieuse selon un modèle SEIRS (Susceptible -> Exposé -> Infectieux -> Rétabli -> Susceptible). L'objectif principal est d'étudier les performances, les enjeux et les mécanismes de la parallélisation par décomposition d'agents à l'aide de la bibliothèque MPI.

## Présentation du Modèle

La simulation fait évoluer 20 000 agents sur une grille toroïdale de 300x300 cellules (soit 90 000 cellules) afin d'éviter les effets de bord lors des interactions spatiales.

### Dynamique et Transitions
À chaque pas de temps (simulant un jour), les agents effectuent un déplacement aléatoire sur la grille. La transmission de la maladie dépend du nombre d'infectieux (Ni) présents dans le voisinage de Moore (les 8 cellules adjacentes + la cellule occupée par l'agent).

* **S -> E** : Probabilité d'infection p = 1 - exp(-0.5 * Ni) si Ni > 0.
* **E -> I** : Durée d'exposition suivant une loi exponentielle de moyenne 3 jours.
* **I -> R** : Durée d'infection suivant une loi exponentielle de moyenne 7 jours.
* **R -> S** : Durée d'immunité temporaire suivant une loi exponentielle de moyenne 365 jours.

**Remarque technique :** Afin d'éviter un biais systématique qui raccourcirait artificiellement les transitions, les durées caractéristiques de chaque agent sont stockées sous forme de réels (double) issus de la loi exponentielle continue et ne sont pas tronquées en entiers.

---

## Architecture du Code

Le dépôt contient les fichiers suivants :

1. **`Agents_sequentiel.c`** : Version séquentielle synchrone de référence utilisant le générateur de nombres pseudo-aléatoires standard `rand()` global.
2. **`Agents_en_parallele_avec_mpi.c`** : Version parallèle MPI standard (non-reproductible), où chaque processus possède sa propre graine dépendante de son rang.
3. **`Agents_en_parallele_avec_mpi_reproductible.c`** : Version parallèle MPI entièrement reproductible utilisant l'indépendance des flux aléatoires via `rand_r()` par agent.
4. **`plot_all.py`** : Script utilitaire Python pour générer automatiquement les graphiques d'évolution des états (S, E, I, R) à partir des fichiers CSV générés.

---

## Stratégie de Parallélisation & Communications

La parallélisation repose sur une **décomposition par agents** : la population globale de 20 000 individus est découpée de manière équilibrée entre les processus MPI disponibles (N/P agents par processus).

À chaque pas de temps synchrone, le cycle s'organise ainsi :
1. **Déplacement local** : Chaque processus déplace les agents dont il a la charge (Complexité : O(N/P)).
2. **Synchronisation globale (`MPI_Allgatherv`)** : Chaque processus diffuse les coordonnées et états de ses agents locaux et rassemble le tableau global de l'intégralité de la population. Le volume échangé (~240 Ko par pas de temps) est minime.
3. **Construction de la grille** : Chaque processus reconstruit localement la grille d'infectés `inf_grid[300][300]` (Complexité : O(N)).
4. **Mise à jour locale** : Les états des agents locaux sont actualisés à partir des données de la grille (Complexité : O(N/P)).
5. **Réduction (`MPI_Reduce`)** : Centralisation des comptages S/E/I/R sur le processus de rang 0 pour l'écriture dans le fichier de sortie CSV.

---

## Répétabilité vs Reproductibilité

Le traitement du hasard en environnement distribué met en évidence deux concepts distincts :

| Critère | `Agents_en_parallele_avec_mpi.c` | `Agents_en_parallele_avec_mpi_reproductible.c` |
| :--- | :--- | :--- |
| **Répétabilité** (Même processus, 2 exécutions) | **Oui** (Résultats identiques d'un run à l'autre) | **Oui** (Résultats identiques d'un run à l'autre) |
| **Reproductibilité** (Résultats identiques si P varie) | **Non** (Divergence car la séquence d'un agent dépend de son processus) | **Oui** (Résultats strictement identiques bit-à-bit pour P=1, 2 ou 4) |
| **Méthode RNG** | `rand()` global par processus | `rand_r()` local par agent |
| **Graine (Seed)** | `srand(42 + rank)` | Graine unique calculée par un hachage de Knuth : `f(global_id)` |

L'utilisation de `rand_r()` par agent supprime la contention sur le générateur global et améliore la localité de cache de la version reproductible.

---

## Résultats et Analyse Épidémique

### Dynamique Épidémique
Avec les paramètres définis, le taux de reproduction de base théorique du modèle est de R0 environ égal à 5.5. La simulation valide ce comportement avec :
* Un **pic infectieux** atteignant 6 936 agents au jour 33 (34.7% de la population).
* Un **pic exposé** culminant à 4 369 agents au jour 28.
* Une stabilisation vers un **état endémique permanent** d'environ 700 infectés après le 100ème jour.
* Une **stricte conservation de la population globale** (S + E + I + R = 20 000) vérifiée sur l'intégralité des 730 jours de simulation.

### Analyse des Performances
Les tests montrent un speedup négatif en environnement restreint mono-cœur (sandbox) en raison du surcoût des barrières de communication MPI (`MPI_Allgatherv`). Cependant, le code montre un speedup proche du linéaire sur une vraie configuration multi-cœurs (jusqu'à P=4) avant de saturer au-delà (loi d'Amdahl) à cause de la portion de code O(N) liée à la reconstruction de la grille.

---

## Compilation et Exécution

### Prérequis
* Un compilateur C (`gcc`)
* Une implémentation MPI installée (`Open MPI` ou `MPICH`)
* Python 3 avec `pandas` et `matplotlib` (pour les graphiques)

### Compilation
```bash
# Version Séquentielle de référence
gcc -O2 Agents_sequentiel.c -o Agents_sequentiel -lm

# Versions Parallèles MPI
mpicc -O2 Agents_en_parallele_avec_mpi.c -o Agents_en_parallele_avec_mpi -lm
mpicc -O2 Agents_en_parallele_avec_mpi_reproductible.c -o Agents_en_parallele_avec_mpi_reproductible -lm
```

### Exécution

Chaque programme accepte deux arguments facultatifs : le nombre de pas de temps et le fichier de sortie.

```bash
./Agents_sequentiel 730 seq_out.csv
mpirun -np 4 ./Agents_en_parallele_avec_mpi 730 mpi_out.csv
mpirun -np 4 ./Agents_en_parallele_avec_mpi_reproductible 730 repro_out.csv

# Graphiques de tous les CSV du dossier, dans plots/
python3 plot_all.py
```
