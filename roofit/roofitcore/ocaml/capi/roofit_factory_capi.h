/* C interface to the OCaml parser of RooWorkspace::factory() expressions.

   roofit_factory_lower() turns an expression into a plan: the steps that
   create the objects it describes, children before their parents, and the
   reduced expression that RooFactoryWSTool::process() returns. Strings with
   holes ("templates") refer to the results of earlier steps, which is how the
   caller passes the names it gave objects on to later steps.

   The OCaml runtime is part of the library that links this interface and
   starts on the first call. Calls may come from any thread. */

#ifndef ROOFIT_FACTORY_CAPI_H
#define ROOFIT_FACTORY_CAPI_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Either text, or the result of step number `ref` when `text` is NULL. */
typedef struct roofit_factory_fragment {
   const char *text;
   size_t ref;
} roofit_factory_fragment;

typedef struct roofit_factory_template {
   const roofit_factory_fragment *fragments;
   size_t n_fragments;
} roofit_factory_template;

typedef enum roofit_factory_step_kind {
   /* A name gobj<N> that is not in the workspace yet. */
   ROOFIT_FACTORY_FRESH_NAME,
   /* $Alias(class_name, name): `name` now means the class `class_name`. */
   ROOFIT_FACTORY_ALIAS,
   /* name[values]: a RooRealVar from 1 to 3 numbers (value, range, or both). */
   ROOFIT_FACTORY_REAL_VAR,
   /* name[values]: a RooCategory from states "label" or "label=index". */
   ROOFIT_FACTORY_CATEGORY,
   /* class_name::instance(args): a special like SUM, or a class constructor.
      Its result is what the special returns, or the instance name. */
   ROOFIT_FACTORY_CREATE
} roofit_factory_step_kind;

typedef struct roofit_factory_step {
   roofit_factory_step_kind kind;
   const char *name;       /* REAL_VAR, CATEGORY, ALIAS */
   const char *class_name; /* CREATE, ALIAS */
   const char *const *values;
   size_t n_values;                  /* REAL_VAR, CATEGORY */
   roofit_factory_template instance; /* CREATE */
   const roofit_factory_template *args;
   size_t n_args; /* CREATE */
   /* CREATE: the automatic name prefix around the call, or NULL. */
   const roofit_factory_template *context;
} roofit_factory_step;

typedef struct roofit_factory_plan {
   const char *error; /* NULL on success; then the fields below are set */
   const roofit_factory_step *steps;
   size_t n_steps;
   roofit_factory_template result;
   void *memory; /* internal */
} roofit_factory_plan;

/* Lowers `expr`. `autoname_prefix` (may be NULL) names objects that the
   expression creates without giving a name. With `toplevel` set, whitespace
   is removed first, as RooFactoryWSTool::process() does. Free the result with
   roofit_factory_plan_free(). */
roofit_factory_plan *roofit_factory_lower(const char *expr, const char *autoname_prefix, int toplevel);

void roofit_factory_plan_free(roofit_factory_plan *plan);

#ifdef __cplusplus
}
#endif

#endif
