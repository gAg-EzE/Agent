/*
 * seir_seq.c — Version séquentielle de référence
 * Compile : gcc -O2 -o seir_seq seir_seq.c -lm
 * Run     : ./seir_seq [n_steps] [output.csv]
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

/* ── Paramètres ─────────────────────────────────────────────── */
#define N         20000
#define GRID      300
#define N_INIT_I  20
#define LAMBDA    0.5

/* États */
#define S 0
#define E 1
#define I 2
#define R 3

/* ── Structure agent ─────────────────────────────────────────── */
typedef struct {
    int    x, y;          /* position */
    int    state;         /* S, E, I, R */
    int    timer;         /* jours dans l'état courant */
    double dE, dI, dR;   /* durées caractéristiques */
} Agent;

/* ── RNG (exactement comme demandé dans le sujet) ────────────── */
static double rand01(void) {
    return rand() / (double)RAND_MAX;
}

static int rand_int(int A, int B) {
    return A + rand() % (B - A + 1);
}

static double neg_exp(double mean) {
    /* negExp: -mean * log(1 - U) avec U in [0,1] */
    double u = rand() / (double)RAND_MAX;
    if (u >= 1.0) u = 1.0 - 1e-15;   /* évite log(0) */
    return -mean * log(1.0 - u);
}

/* ── Initialisation ──────────────────────────────────────────── */
static void init_agent(Agent *a, int state) {
    a->state = state;
    a->timer = 0;
    a->x     = rand_int(0, GRID - 1);
    a->y     = rand_int(0, GRID - 1);
    a->dE    = neg_exp(3.0);
    a->dI    = neg_exp(7.0);
    a->dR    = neg_exp(365.0);
}

/* ── Grille auxiliaire des infectés ─────────────────────────── */
static int inf_grid[GRID][GRID];

static void build_inf_grid(Agent *agents, int n) {
    for (int i = 0; i < GRID; i++)
        for (int j = 0; j < GRID; j++)
            inf_grid[i][j] = 0;
    for (int k = 0; k < n; k++)
        if (agents[k].state == I)
            inf_grid[agents[k].x][agents[k].y]++;
}

/* Voisinage de Moore (8 + cellule propre = 9 cellules, torique) */
static int moore_count(int x, int y) {
    int c = 0;
    for (int dx = -1; dx <= 1; dx++)
        for (int dy = -1; dy <= 1; dy++)
            c += inf_grid[(x + dx + GRID) % GRID][(y + dy + GRID) % GRID];
    return c;
}

/* ── Un pas de temps (synchrone) ─────────────────────────────── */
static void step(Agent *agents, int n) {

    /* 1. Déplacements (instant t) */
    for (int k = 0; k < n; k++) {
        agents[k].x = rand_int(0, GRID - 1);
        agents[k].y = rand_int(0, GRID - 1);
    }

    /* 2. Grille infectés après déplacement */
    build_inf_grid(agents, n);

    /* 3. Mises à jour d'état (instant t+1) */
    for (int k = 0; k < n; k++) {
        Agent *a = &agents[k];
        switch (a->state) {

        case S: {
            int ni = moore_count(a->x, a->y);
            if (ni > 0) {
                double p = 1.0 - exp(-LAMBDA * ni);
                if (rand01() < p) { a->state = E; a->timer = 0; }
            }
            break;
        }
        case E:
            a->timer++;
            if ((double)a->timer > a->dE) { a->state = I; a->timer = 0; }
            break;

        case I:
            a->timer++;
            if ((double)a->timer > a->dI) { a->state = R; a->timer = 0; }
            break;

        case R:
            a->timer++;
            if ((double)a->timer > a->dR) { a->state = S; a->timer = 0; }
            break;
        }
    }
}

/* ── Main ─────────────────────────────────────────────────────── */
int main(int argc, char **argv) {
    int   n_steps  = (argc > 1) ? atoi(argv[1]) : 730;
    const char *out = (argc > 2) ? argv[2] : "seq_out.csv";

    srand(42);

    Agent *agents = malloc(N * sizeof(Agent));
    for (int k = 0; k < N - N_INIT_I; k++) init_agent(&agents[k], S);
    for (int k = N - N_INIT_I; k < N;  k++) init_agent(&agents[k], I);

    FILE *f = fopen(out, "w");
    fprintf(f, "step,S,E,I,R\n");

    clock_t t0 = clock();

    for (int s = 0; s <= n_steps; s++) {
        /* Comptage */
        int cnt[4] = {0, 0, 0, 0};
        for (int k = 0; k < N; k++) cnt[agents[k].state]++;
        fprintf(f, "%d,%d,%d,%d,%d\n", s, cnt[S], cnt[E], cnt[I], cnt[R]);

        if (s < n_steps) step(agents, N);
    }

    double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(stderr, "Séquentiel : %.3f s (%d pas)\n", elapsed, n_steps);

    fclose(f);
    free(agents);
    return 0;
}