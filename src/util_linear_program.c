/*=====================================================================*
 * The GLPK runtime of util_linear_program, loaded at run time.
 *
 * The prototypes and the layouts of glp_smcp and glp_iocp come from the
 * official glpk.h, needed when this file is compiled; no layout is
 * restated here. The entry points are resolved by dlopen/dlsym, so no
 * program links GLPK; the runtime's major version must equal the
 * header's. Without the header, or without a matching runtime, every
 * status is LINEAR_PROGRAM_UNAVAILABLE.
 *
 * Statuses and the dual convention are those of util_linear_program.f90:
 * the dual of a row is minus GLPK's, so that for a minimum
 *
 *      L = c.x + c0 + dual.(A x - b),   c + A^T dual = 0 at free columns.
 *
 * GLPK terminates the process on malformed input, so indices, bounds and
 * duplicate triplets are resolved here before any GLPK call, and a
 * program without a nonzero coefficient (zero rows, zero columns, or
 * every entry cancelled) is solved here, never passed to GLPK. That
 * path too runs only with the runtime loaded, so without it every
 * status remains LINEAR_PROGRAM_UNAVAILABLE.
 *=====================================================================*/
#include <stdlib.h>
#include <float.h>
#include <limits.h>

#define LINEAR_PROGRAM_NOT_SOLVED    0
#define LINEAR_PROGRAM_OPTIMAL       1
#define LINEAR_PROGRAM_INFEASIBLE    2
#define LINEAR_PROGRAM_UNBOUNDED     3
#define LINEAR_PROGRAM_TIME_LIMITED  4
#define LINEAR_PROGRAM_NO_INCUMBENT  5
#define LINEAR_PROGRAM_UNAVAILABLE   6
#define LINEAR_PROGRAM_FAILED        7
#define LINEAR_PROGRAM_INVALID       8

#if defined(__has_include)
#  if __has_include(<glpk.h>)
#    define UTIL_LINEAR_PROGRAM_GLPK 1
#  endif
#endif

#ifdef UTIL_LINEAR_PROGRAM_GLPK
#include <dlfcn.h>
#include <fenv.h>
#include <math.h>
#include <pthread.h>
#include <glpk.h>

#define GLPK_ENTRIES(X) \
  X(glp_version) X(glp_create_prob) X(glp_delete_prob) X(glp_set_obj_dir) X(glp_set_obj_coef) \
  X(glp_add_rows) X(glp_add_cols) X(glp_set_row_bnds) X(glp_set_col_bnds) X(glp_set_col_kind) \
  X(glp_load_matrix) X(glp_init_smcp) X(glp_simplex) X(glp_get_status) X(glp_get_obj_val) \
  X(glp_get_col_prim) X(glp_get_row_dual) X(glp_init_iocp) X(glp_intopt) X(glp_mip_status) \
  X(glp_mip_obj_val) X(glp_mip_col_val) X(glp_ios_best_node) X(glp_ios_node_bound)

#define GLPK_DECLARE(name) static __typeof__(name) *glpk_##name = NULL;
GLPK_ENTRIES(GLPK_DECLARE)

/* 0 not attempted, 1 loaded, -1 unavailable */
static int glpk_state = 0;

static void glpk_initialise(void)
{
  static const char *names[] = {"libglpk.so.40", "libglpk.so", NULL};
  void *library = NULL;
  const char *version;
  int n;
  if (glpk_state != 0) return;
  glpk_state = -1;
  for (n = 0; names[n] != NULL && library == NULL; n++) library = dlopen(names[n], RTLD_NOW | RTLD_LOCAL);
  if (library == NULL) return;
#define GLPK_RESOLVE(name) \
  *(void **)(&glpk_##name) = dlsym(library, #name); \
  if (glpk_##name == NULL) { dlclose(library); return; }
  GLPK_ENTRIES(GLPK_RESOLVE)
  version = glpk_glp_version();
  if (version == NULL || atoi(version) != GLP_MAJOR_VERSION) { dlclose(library); return; }
  glpk_state = 1;
  return;
}

static pthread_once_t glpk_once = PTHREAD_ONCE_INIT;
static pthread_mutex_t glpk_solver_mutex = PTHREAD_MUTEX_INITIALIZER;
static int glpk_loaded(void) {
  pthread_once(&glpk_once,glpk_initialise);
  return glpk_state > 0;
}

typedef struct { int row, column; double value; } triplet;

static int triplet_order(const void *a, const void *b)
{
  const triplet *s = a, *t = b;
  if (s->row != t->row) return s->row < t->row ? -1 : 1;
  if (s->column != t->column) return s->column < t->column ? -1 : 1;
  return 0;
}

/* The bound type of [lower, upper], an absent bound at -DBL_MAX/+DBL_MAX or beyond */
static int bound_type(double lower, double upper)
{
  int below = lower > -DBL_MAX, above = upper < DBL_MAX;
  if (below && above) return lower == upper ? GLP_FX : GLP_DB;
  if (below) return GLP_LO;
  if (above) return GLP_UP;
  return GLP_FR;
}

/* The largest, over the search, of the least local bound of an active
   subproblem: at each moment a lower bound of every integer point not
   yet excluded */
typedef struct { int found; double bound; } tree_bound;

static void recorded_bound(glp_tree *tree, void *info)
{
  tree_bound *b = info;
  int p = glpk_glp_ios_best_node(tree);
  double value;
  if (p == 0) return;
  value = glpk_glp_ios_node_bound(tree, p);
  if (!b->found || value > b->bound) { b->found = 1; b->bound = value; }
}

/* A program with no nonzero coefficient (no row, no column, or every
   entry cancelled), solved here: glp_add_rows(0) and glp_add_cols(0)
   terminate the process, and GLPK's trivial-program and branch-and-bound
   paths are not relied on. Each row's activity is zero, so the program
   is infeasible unless every row admits zero; each column is then
   optimised alone over its bounds (a free direction of descent is
   unbounded), the integral ones over their integral points. The row
   multipliers are zero: with A = 0 they enter no stationarity and every
   complementarity holds. Statuses follow glpk_program: an unbounded
   relaxation leaves the integer program not solved, and without an
   integral column it is not solved either. */
static void trivial_program(int rows, int columns, const double *row_lower, const double *row_upper,
                            const double *column_lower, const double *column_upper, const double *objective,
                            double constant, const int *integral, int any_integral,
                            int *relaxation_status, double *relaxation_objective, double *primal, double *dual,
                            int *integer_status, double *integer_objective, double *integer_primal,
                            double *lower_bound)
{
  double value = constant, integer_value = constant;
  int i, j, integer_feasible = 1;
  for (i = 0; i < rows; i++) {
    if (row_lower[i] > 0.0 || row_upper[i] < 0.0) {
      *relaxation_status = LINEAR_PROGRAM_INFEASIBLE;
      *integer_status = LINEAR_PROGRAM_INFEASIBLE;
      return;
    }
  }
  for (j = 0; j < columns; j++) {
    double lower = column_lower[j], upper = column_upper[j], c = objective[j], x, least, most;
    int below = lower > -DBL_MAX, above = upper < DBL_MAX;
    if ((c > 0.0 && !below) || (c < 0.0 && !above)) {
      *relaxation_status = LINEAR_PROGRAM_UNBOUNDED;
      return;
    }
    x = c > 0.0 ? lower : c < 0.0 ? upper : below ? lower : above ? upper : 0.0;
    primal[j] = x;
    value += c * x;
    if (integral[j]) {
      least = below ? ceil(lower) : -DBL_MAX;
      most = above ? floor(upper) : DBL_MAX;
      if (least > most) integer_feasible = 0;
      x = c > 0.0 ? least : c < 0.0 ? most : below ? least : above ? most : 0.0;
    }
    integer_primal[j] = x;
    integer_value += c * x;
  }
  for (i = 0; i < rows; i++) dual[i] = 0.0;
  *relaxation_status = LINEAR_PROGRAM_OPTIMAL;
  *relaxation_objective = value;
  *lower_bound = value;
  if (!any_integral) return;
  if (!integer_feasible) {
    *integer_status = LINEAR_PROGRAM_INFEASIBLE;
    return;
  }
  *integer_status = LINEAR_PROGRAM_OPTIMAL;
  *integer_objective = integer_value;
  *lower_bound = integer_value;
}

/* The relaxation and the integer program, the runtime loaded */
static void glpk_program(int rows, int columns, int entries, const int *row, const int *column,
                         const double *entry, const double *row_lower, const double *row_upper,
                         const double *column_lower, const double *column_upper, const double *objective,
                         double constant, const int *integral, int milliseconds,
                         int *relaxation_status, double *relaxation_objective, double *primal, double *dual,
                         int *integer_status, double *integer_objective, double *integer_primal,
                         double *lower_bound)
{
  glp_prob *program;
  glp_smcp simplex;
  glp_iocp search;
  tree_bound bound = {0, 0.0};
  triplet *merged;
  int *ia, *ja;
  double *ar;
  int t, n, i, j, status, any_integral = 0;
  if (rows < 0 || columns < 0 || entries < 0 || entries == INT_MAX) {
    *relaxation_status = LINEAR_PROGRAM_INVALID;
    *integer_status = LINEAR_PROGRAM_INVALID;
    return;
  }
  for (t = 0; t < entries; t++) {
    if (row[t] < 1 || row[t] > rows || column[t] < 1 || column[t] > columns) {
      *relaxation_status = LINEAR_PROGRAM_INVALID;
      *integer_status = LINEAR_PROGRAM_INVALID;
      return;
    }
  }
  /* an empty interval is infeasible before any solve */
  for (i = 0; i < rows; i++) {
    if (row_lower[i] > row_upper[i]) {
      *relaxation_status = LINEAR_PROGRAM_INFEASIBLE;
      *integer_status = LINEAR_PROGRAM_INFEASIBLE;
      return;
    }
  }
  for (j = 0; j < columns; j++) {
    if (column_lower[j] > column_upper[j]) {
      *relaxation_status = LINEAR_PROGRAM_INFEASIBLE;
      *integer_status = LINEAR_PROGRAM_INFEASIBLE;
      return;
    }
    if (integral[j]) any_integral = 1;
  }

  /* duplicates summed, zeros dropped; GLPK refuses both */
  merged = malloc((size_t)(entries > 0 ? entries : 1) * sizeof(triplet));
  ia = malloc((size_t)(entries + 1) * sizeof(int));
  ja = malloc((size_t)(entries + 1) * sizeof(int));
  ar = malloc((size_t)(entries + 1) * sizeof(double));
  if (merged == NULL || ia == NULL || ja == NULL || ar == NULL) {
    free(merged); free(ia); free(ja); free(ar);
    *relaxation_status = LINEAR_PROGRAM_FAILED;
    *integer_status = LINEAR_PROGRAM_FAILED;
    return;
  }
  for (t = 0; t < entries; t++) {
    merged[t].row = row[t]; merged[t].column = column[t]; merged[t].value = entry[t];
  }
  qsort(merged, (size_t)entries, sizeof(triplet), triplet_order);
  n = 0;
  for (t = 0; t < entries; t++) {
    if (n > 0 && ia[n] == merged[t].row && ja[n] == merged[t].column) {
      ar[n] += merged[t].value;
      if (!isfinite(ar[n])) {
        free(merged); free(ia); free(ja); free(ar);
        *relaxation_status = LINEAR_PROGRAM_INVALID;
        *integer_status = LINEAR_PROGRAM_INVALID;
        return;
      }
    } else {
      if (n > 0 && ar[n] == 0.0) n--;
      n++;
      ia[n] = merged[t].row; ja[n] = merged[t].column; ar[n] = merged[t].value;
    }
  }
  if (n > 0 && ar[n] == 0.0) n--;
  free(merged);
  if (n == 0) {
    free(ia); free(ja); free(ar);
    trivial_program(rows, columns, row_lower, row_upper, column_lower, column_upper, objective, constant, integral,
                    any_integral, relaxation_status, relaxation_objective, primal, dual, integer_status,
                    integer_objective, integer_primal, lower_bound);
    return;
  }

  /* a nonzero entry: rows >= 1 and columns >= 1 below */
  program = glpk_glp_create_prob();
  glpk_glp_set_obj_dir(program, GLP_MIN);
  if (rows > 0) glpk_glp_add_rows(program, rows);
  if (columns > 0) glpk_glp_add_cols(program, columns);
  for (i = 0; i < rows; i++)
    glpk_glp_set_row_bnds(program, i + 1, bound_type(row_lower[i], row_upper[i]), row_lower[i], row_upper[i]);
  for (j = 0; j < columns; j++) {
    glpk_glp_set_col_bnds(program, j + 1, bound_type(column_lower[j], column_upper[j]), column_lower[j],
                          column_upper[j]);
    glpk_glp_set_obj_coef(program, j + 1, objective[j]);
  }
  glpk_glp_set_obj_coef(program, 0, constant);
  glpk_glp_load_matrix(program, n, ia, ja, ar);
  free(ia); free(ja); free(ar);

  /* the relaxation, without presolve so that the basis and the row duals are of this program */
  glpk_glp_init_smcp(&simplex);
  simplex.msg_lev = GLP_MSG_OFF;
  simplex.presolve = GLP_OFF;
  simplex.tm_lim = milliseconds;
  status = glpk_glp_simplex(program, &simplex);
  if (status == 0) {
    switch (glpk_glp_get_status(program)) {
    case GLP_OPT:
      *relaxation_status = LINEAR_PROGRAM_OPTIMAL;
      break;
    case GLP_NOFEAS:
      *relaxation_status = LINEAR_PROGRAM_INFEASIBLE;
      *integer_status = LINEAR_PROGRAM_INFEASIBLE;
      break;
    case GLP_UNBND:
      *relaxation_status = LINEAR_PROGRAM_UNBOUNDED;
      break;
    default:
      *relaxation_status = LINEAR_PROGRAM_FAILED;
      *integer_status = LINEAR_PROGRAM_FAILED;
    }
  } else if (status == GLP_ETMLIM || status == GLP_EITLIM) {
    *relaxation_status = LINEAR_PROGRAM_TIME_LIMITED;
    *integer_status = LINEAR_PROGRAM_NO_INCUMBENT;
  } else {
    *relaxation_status = LINEAR_PROGRAM_FAILED;
    *integer_status = LINEAR_PROGRAM_FAILED;
  }
  if (*relaxation_status != LINEAR_PROGRAM_OPTIMAL) {
    glpk_glp_delete_prob(program);
    return;
  }
  *relaxation_objective = glpk_glp_get_obj_val(program);
  *lower_bound = *relaxation_objective;
  for (j = 0; j < columns; j++) primal[j] = glpk_glp_get_col_prim(program, j + 1);
  for (i = 0; i < rows; i++) dual[i] = -glpk_glp_get_row_dual(program, i + 1);
  if (!any_integral) {
    glpk_glp_delete_prob(program);
    return;
  }

  /* the integer program by branch and bound from the optimal basis; the
     kinds change no bound, so the basis remains that of the relaxation */
  for (j = 0; j < columns; j++)
    if (integral[j]) glpk_glp_set_col_kind(program, j + 1, GLP_IV);
  glpk_glp_init_iocp(&search);
  search.msg_lev = GLP_MSG_OFF;
  search.presolve = GLP_OFF;
  search.mip_gap = 0.0;
  search.tm_lim = milliseconds;
  search.cb_func = recorded_bound;
  search.cb_info = &bound;
  status = glpk_glp_intopt(program, &search);
  if (status == GLP_EROOT) {
    /* the basis refused: the MIP presolver solves its own relaxation,
       whose subproblem bounds are not recorded (they are of the reduced
       program), so the relaxation bounds a time-limited search */
    search.presolve = GLP_ON;
    search.cb_func = NULL;
    search.cb_info = NULL;
    status = glpk_glp_intopt(program, &search);
  }
  i = glpk_glp_mip_status(program);
  if (status == 0 && i == GLP_OPT) {
    *integer_status = LINEAR_PROGRAM_OPTIMAL;
  } else if ((status == 0 && i == GLP_NOFEAS) || status == GLP_ENOPFS) {
    *integer_status = LINEAR_PROGRAM_INFEASIBLE;
  } else if (status == GLP_ETMLIM || status == GLP_ESTOP || status == GLP_EMIPGAP) {
    *integer_status = i == GLP_FEAS ? LINEAR_PROGRAM_TIME_LIMITED : LINEAR_PROGRAM_NO_INCUMBENT;
  } else {
    *integer_status = LINEAR_PROGRAM_FAILED;
  }
  if (*integer_status == LINEAR_PROGRAM_OPTIMAL || *integer_status == LINEAR_PROGRAM_TIME_LIMITED) {
    *integer_objective = glpk_glp_mip_obj_val(program);
    for (j = 0; j < columns; j++) integer_primal[j] = glpk_glp_mip_col_val(program, j + 1);
  }
  if (*integer_status == LINEAR_PROGRAM_OPTIMAL) {
    *lower_bound = *integer_objective;
  } else if (bound.found && bound.bound > *lower_bound) {
    /* a subproblem bound above the incumbent proves the incumbent's objective */
    *lower_bound = *integer_status == LINEAR_PROGRAM_TIME_LIMITED && bound.bound > *integer_objective
                   ? *integer_objective : bound.bound;
  }
  glpk_glp_delete_prob(program);
}
#endif

int util_linear_program_available(void)
{
#ifdef UTIL_LINEAR_PROGRAM_GLPK
  return glpk_loaded();
#else
  return 0;
#endif
}

/* GLPK runs with floating-point traps held (a debug build of the caller
   traps underflow), and the caller's environment and flags restored */
void util_linear_program_glpk(int rows, int columns, int entries, const int *row, const int *column,
                              const double *entry, const double *row_lower, const double *row_upper,
                              const double *column_lower, const double *column_upper, const double *objective,
                              double constant, const int *integral, int milliseconds,
                              int *relaxation_status, double *relaxation_objective, double *primal, double *dual,
                              int *integer_status, double *integer_objective, double *integer_primal,
                              double *lower_bound)
{
#ifdef UTIL_LINEAR_PROGRAM_GLPK
  fenv_t environment;
#endif
  *relaxation_status = LINEAR_PROGRAM_NOT_SOLVED;
  *integer_status = LINEAR_PROGRAM_NOT_SOLVED;
  *relaxation_objective = DBL_MAX;
  *integer_objective = DBL_MAX;
  *lower_bound = -DBL_MAX;
#ifdef UTIL_LINEAR_PROGRAM_GLPK
  if (glpk_loaded()) {
    pthread_mutex_lock(&glpk_solver_mutex);
    feholdexcept(&environment);
    glpk_program(rows, columns, entries, row, column, entry, row_lower, row_upper, column_lower, column_upper,
                 objective, constant, integral, milliseconds, relaxation_status, relaxation_objective, primal,
                 dual, integer_status, integer_objective, integer_primal, lower_bound);
    fesetenv(&environment);
    pthread_mutex_unlock(&glpk_solver_mutex);
    return;
  }
#else
  (void)rows; (void)columns; (void)entries; (void)row; (void)column; (void)entry; (void)row_lower;
  (void)row_upper; (void)column_lower; (void)column_upper; (void)objective; (void)constant; (void)integral;
  (void)milliseconds; (void)primal; (void)dual; (void)integer_primal;
#endif
  *relaxation_status = LINEAR_PROGRAM_UNAVAILABLE;
  *integer_status = LINEAR_PROGRAM_UNAVAILABLE;
}
