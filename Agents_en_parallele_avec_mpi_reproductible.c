/*
 * seir_mpi_repro.c — Version parallèle MPI REPRODUCTIBLE
 *
 * Différence avec MPI simple :
 *   Chaque agent possède sa propre graine (unsigned int seed)
 *   dérivée de son identifiant global. On utilise rand_r() au
 *   lieu de rand() → séquence identique quel que soit P.
 *
 * Compile : mpicc -O2 -o seir_mpi_repro seir_mpi_repro.c -lm
 * Run     : mpirun -np <P> ./seir_mpi_repro [n_steps] [output.csv]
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

/* ── Structure agent (avec seed propre) ──────────────────────── */
typedef struct {
    int          x, y, state, timer;
    double       dE, dI, dR;
    unsigned int seed;    /* ← clé de la reproductibilité */
} Agent;

typedef struct { int x, y, state; } Slot;

/* ── RNG par agent ───────────────────────────────────────────── */
static double a_rand01(Agent *a) {
    return rand_r(&a->seed) / (double)RAND_MAX;
}
static int a_rand_int(Agent *a, int A, int B) {
    return A + rand_r(&a->seed) % (B - A + 1);
}
static double a_neg_exp(Agent *a, double m) {
    double u = a_rand01(a);
    if (u >= 1.0) u = 1.0 - 1e-15;
    return -m * log(1.0 - u);
}

/* ── Initialisation (seed dérivée de l'id global) ────────────── */
static void init_agent(Agent *a, int state, int global_id) {
    /* Hachage de Knuth : bijection uint → uint de bonne qualité */
    a->seed  = (unsigned int)(global_id + 1) * 2654435761u ^ 42u;
    a->state = state; a->timer = 0;
    a->x  = a_rand_int(a, 0, GRID-1);
    a->y  = a_rand_int(a, 0, GRID-1);
    a->dE = a_neg_exp(a, 3.0);
    a->dI = a_neg_exp(a, 7.0);
    a->dR = a_neg_exp(a, 365.0);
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
    const char *out = (argc > 2) ? argv[2] : "repro_out.csv";

    int base    = N / nproc;
    int rem     = N % nproc;
    int local_n = base + (rank < rem ? 1 : 0);
    int offset  = rank * base + (rank < rem ? rank : rem);

    int *rcounts = malloc(nproc * sizeof(int));
    int *displs  = malloc(nproc * sizeof(int));
    for (int r = 0; r < nproc; r++) {
        int nr = base + (r < rem ? 1 : 0);
        rcounts[r] = nr * 3;
        displs[r]  = (r == 0) ? 0 : displs[r-1] + rcounts[r-1];
    }

    Agent *agents    = malloc(local_n * sizeof(Agent));
    Slot  *local_buf = malloc(local_n * sizeof(Slot));
    Slot  *global    = malloc(N       * sizeof(Slot));

    /* Init : chaque processus crée directement SES agents */
    for (int i = 0; i < local_n; i++) {
        int gid   = offset + i;
        int state = (gid >= N - N_INIT_I) ? I : S;
        init_agent(&agents[i], state, gid);
    }

    FILE *f = NULL;
    if (rank == 0) {
        f = fopen(out, "w");
        fprintf(f, "step,S,E,I,R\n");
    }

    double t0 = MPI_Wtime();

    for (int s = 0; s <= n_steps; s++) {
        long lc[4] = {0,0,0,0};
        for (int k = 0; k < local_n; k++) lc[agents[k].state]++;
        long gc[4];
        MPI_Reduce(lc, gc, 4, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if (rank == 0)
            fprintf(f, "%d,%ld,%ld,%ld,%ld\n", s, gc[S], gc[E], gc[I], gc[R]);

        if (s == n_steps) break;

        /* Déplacements */
        for (int k = 0; k < local_n; k++) {
            agents[k].x = a_rand_int(&agents[k], 0, GRID-1);
            agents[k].y = a_rand_int(&agents[k], 0, GRID-1);
        }

        /* Allgatherv */
        for (int k = 0; k < local_n; k++) {
            local_buf[k] = (Slot){ agents[k].x, agents[k].y, agents[k].state };
        }
        MPI_Allgatherv(local_buf, local_n * 3, MPI_INT,
                       global,    rcounts,  displs, MPI_INT,
                       MPI_COMM_WORLD);

        build_inf_grid(global, N);

        for (int k = 0; k < local_n; k++) {
            Agent *a = &agents[k];
            switch (a->state) {
            case S: {
                int ni = moore_count(a->x, a->y);
                if (ni > 0 && a_rand01(a) < 1.0 - exp(-LAMBDA * ni))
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
        fprintf(stderr, "MPI-repro P=%d : %.3f s (%d pas)\n", nproc, elapsed, n_steps);
        FILE *ft = fopen("timing_repro.csv", "a");
        fprintf(ft, "%d,%.6f\n", nproc, elapsed);
        fclose(ft);
    }

    free(agents); free(local_buf); free(global);
    free(rcounts); free(displs);
    MPI_Finalize();
    return 0;
}
