/*
 * seir_mpi.c — Version parallèle MPI (non-reproductible)
 *
 * Stratégie : décomposition par agents.
 *   - Chaque processus gère N/P agents.
 *   - MPI_Allgatherv partage positions+états à chaque pas.
 *   - RNG : rand() global par processus, seed = 42 + rank.
 *     → non-reproductible si P change (voir seir_mpi_repro.c).
 *
 * Compile : mpicc -O2 -o seir_mpi seir_mpi.c -lm
 * Run     : mpirun -np <P> ./seir_mpi [n_steps] [output.csv]
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

#define N         20000
#define GRID      300
#define N_INIT_I  20
#define LAMBDA    0.5

#define S 0
#define E 1
#define I 2
#define R 3

/* ── Structure agent ─────────────────────────────────────────── */
typedef struct {
    int    x, y, state, timer;
    double dE, dI, dR;
} Agent;

/* Buffer compact échangé par MPI (3 ints = x, y, state) */
typedef struct { int x, y, state; } Slot;

/* ── RNG (conforme au sujet) ─────────────────────────────────── */
static double rand01(void)          { return rand() / (double)RAND_MAX; }
static int    rand_int(int A, int B){ return A + rand() % (B - A + 1); }
static double neg_exp(double m)     {
    double u = rand01();
    if (u >= 1.0) u = 1.0 - 1e-15;
    return -m * log(1.0 - u);
}

/* ── Initialisation ──────────────────────────────────────────── */
static void init_agent(Agent *a, int state) {
    a->state = state; a->timer = 0;
    a->x = rand_int(0, GRID-1);
    a->y = rand_int(0, GRID-1);
    a->dE = neg_exp(3.0);
    a->dI = neg_exp(7.0);
    a->dR = neg_exp(365.0);
}

/* ── Grille infectés ─────────────────────────────────────────── */
static int inf_grid[GRID][GRID];

static void build_inf_grid(const Slot *global, int n) {
    for (int i = 0; i < GRID; i++)
        for (int j = 0; j < GRID; j++)
            inf_grid[i][j] = 0;
    for (int k = 0; k < n; k++)
        if (global[k].state == I)
            inf_grid[global[k].x][global[k].y]++;
}

static int moore_count(int x, int y) {
    int c = 0;
    for (int dx = -1; dx <= 1; dx++)
        for (int dy = -1; dy <= 1; dy++)
            c += inf_grid[(x+dx+GRID)%GRID][(y+dy+GRID)%GRID];
    return c;
}

/* ── Main ─────────────────────────────────────────────────────── */
int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    int n_steps = (argc > 1) ? atoi(argv[1]) : 365;
    const char *out = (argc > 2) ? argv[2] : "mpi_out.csv";

    /* ── Répartition agents ──────────────────────────────────── */
    int base  = N / nproc;
    int rem   = N % nproc;
    int local_n = base + (rank < rem ? 1 : 0);
    int offset  = rank * base + (rank < rem ? rank : rem);

    /* Paramètres Allgatherv */
    int *rcounts = malloc(nproc * sizeof(int));
    int *displs  = malloc(nproc * sizeof(int));
    for (int r = 0; r < nproc; r++) {
        int nr = base + (r < rem ? 1 : 0);
        rcounts[r] = nr * 3;
        displs[r]  = (r == 0) ? 0 : displs[r-1] + rcounts[r-1];
    }

    /* ── Allocation ──────────────────────────────────────────── */
    Agent *agents    = malloc(local_n * sizeof(Agent));
    Slot  *local_buf = malloc(local_n * sizeof(Slot));
    Slot  *global    = malloc(N       * sizeof(Slot));

    /* ── Initialisation reproductible des agents ─────────────── */
    /* Rang 0 génère tous les agents avec srand(42), distribue   */
    if (rank == 0) {
        srand(42);
        Agent *all = malloc(N * sizeof(Agent));
        for (int k = 0; k < N - N_INIT_I; k++) init_agent(&all[k], S);
        for (int k = N - N_INIT_I; k < N;  k++) init_agent(&all[k], I);

        /* Copier la part locale */
        for (int i = 0; i < local_n; i++) agents[i] = all[offset + i];

        /* Envoyer les parts aux autres rangs */
        for (int r = 1; r < nproc; r++) {
            int nr_r   = base + (r < rem ? 1 : 0);
            int off_r  = r * base + (r < rem ? r : rem);
            MPI_Send(&all[off_r], nr_r * sizeof(Agent), MPI_BYTE, r, 0, MPI_COMM_WORLD);
        }
        free(all);
    } else {
        MPI_Recv(agents, local_n * sizeof(Agent), MPI_BYTE, 0, 0, MPI_COMM_WORLD,
                 MPI_STATUS_IGNORE);
        srand(42 + rank);   /* seed locale pour les déplacements */
    }

    /* ── Fichier CSV (rang 0 seulement) ─────────────────────── */
    FILE *f = NULL;
    if (rank == 0) {
        f = fopen(out, "w");
        fprintf(f, "step,S,E,I,R\n");
    }

    double t0 = MPI_Wtime();

    for (int s = 0; s <= n_steps; s++) {

        /* Comptage local → Reduce sur rang 0 */
        long lc[4] = {0, 0, 0, 0};
        for (int k = 0; k < local_n; k++) lc[agents[k].state]++;
        long gc[4];
        MPI_Reduce(lc, gc, 4, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if (rank == 0)
            fprintf(f, "%d,%ld,%ld,%ld,%ld\n", s, gc[S], gc[E], gc[I], gc[R]);

        if (s == n_steps) break;

        /* 1. Déplacements */
        for (int k = 0; k < local_n; k++) {
            agents[k].x = rand_int(0, GRID-1);
            agents[k].y = rand_int(0, GRID-1);
        }

        /* 2. Allgatherv → positions+états globaux */
        for (int k = 0; k < local_n; k++) {
            local_buf[k].x     = agents[k].x;
            local_buf[k].y     = agents[k].y;
            local_buf[k].state = agents[k].state;
        }
        MPI_Allgatherv(local_buf, local_n * 3, MPI_INT,
                       global,    rcounts,  displs, MPI_INT,
                       MPI_COMM_WORLD);

        /* 3. Grille infectés */
        build_inf_grid(global, N);

        /* 4. Mise à jour états (synchrone) */
        for (int k = 0; k < local_n; k++) {
            Agent *a = &agents[k];
            switch (a->state) {
            case S: {
                int ni = moore_count(a->x, a->y);
                if (ni > 0 && rand01() < 1.0 - exp(-LAMBDA * ni))
                    { a->state = E; a->timer = 0; }
                break;
            }
            case E:
                if (++(a->timer) > (int)a->dE) { a->state = I; a->timer = 0; }
                break;
            case I:
                if (++(a->timer) > (int)a->dI) { a->state = R; a->timer = 0; }
                break;
            case R:
                if (++(a->timer) > (int)a->dR) { a->state = S; a->timer = 0; }
                break;
            }
        }
    }

    double elapsed = MPI_Wtime() - t0;

    if (rank == 0) {
        fclose(f);
        fprintf(stderr, "MPI P=%d : %.3f s (%d pas)\n", nproc, elapsed, n_steps);
        /* Écriture temps pour script de speedup */
        FILE *ft = fopen("timing_mpi.csv", "a");
        fprintf(ft, "%d,%.6f\n", nproc, elapsed);
        fclose(ft);
    }

    free(agents); free(local_buf); free(global);
    free(rcounts); free(displs);
    MPI_Finalize();
    return 0;
}