/* Implementation of roofit_factory_capi.h on top of the OCaml runtime.

   Each call converts the OCaml plan into plain C structs before returning, so
   the caller never holds an OCaml value, and the runtime lock is only taken
   for the duration of the call. The conversion reads the OCaml values
   directly: the tags and field orders below follow the types in
   ../lib/plan.ml. */

#include "roofit_factory_capi.h"

#include <caml/alloc.h>
#include <caml/callback.h>
#include <caml/memory.h>
#include <caml/mlvalues.h>
#include <caml/printexc.h>
#include <caml/threads.h>

#include <pthread.h>
#include <stdalign.h>
#include <stdlib.h>
#include <string.h>

/* All memory of a plan lives in a chain of blocks that is freed at once. */
typedef struct block {
   struct block *next;
   size_t used;
   size_t size;
   max_align_t data[];
} block;

static void *allocate(block **memory, size_t n)
{
   if (n == 0)
      return NULL;
   n = (n + alignof(max_align_t) - 1) / alignof(max_align_t) * alignof(max_align_t);
   if (*memory == NULL || (*memory)->used + n > (*memory)->size) {
      size_t size = n > 4096 ? n : 4096;
      block *b = malloc(sizeof(block) + size);
      if (b == NULL)
         abort();
      b->next = *memory;
      b->used = 0;
      b->size = size;
      *memory = b;
   }
   void *p = (char *)(*memory)->data + (*memory)->used;
   (*memory)->used += n;
   return p;
}

static const char *copy_cstring(block **memory, const char *s, size_t n)
{
   char *copy = allocate(memory, n + 1);
   memcpy(copy, s, n);
   copy[n] = '\0';
   return copy;
}

static const char *copy_string(block **memory, value s)
{
   return copy_cstring(memory, String_val(s), caml_string_length(s));
}

static size_t list_length(value list)
{
   size_t n = 0;
   for (; list != Val_emptylist; list = Field(list, 1))
      ++n;
   return n;
}

/* Plan.fragment = Text of string | Ref of int */
static roofit_factory_template convert_template(block **memory, value list)
{
   roofit_factory_template t;
   t.n_fragments = list_length(list);
   roofit_factory_fragment *fragments = allocate(memory, t.n_fragments * sizeof *fragments);
   for (size_t i = 0; list != Val_emptylist; list = Field(list, 1), ++i) {
      value fragment = Field(list, 0);
      if (Tag_val(fragment) == 0) {
         fragments[i].text = copy_string(memory, Field(fragment, 0));
         fragments[i].ref = 0;
      } else {
         fragments[i].text = NULL;
         fragments[i].ref = Long_val(Field(fragment, 0));
      }
   }
   t.fragments = fragments;
   return t;
}

static const roofit_factory_template *convert_templates(block **memory, value list, size_t *n)
{
   *n = list_length(list);
   roofit_factory_template *templates = allocate(memory, *n * sizeof *templates);
   for (size_t i = 0; list != Val_emptylist; list = Field(list, 1), ++i)
      templates[i] = convert_template(memory, Field(list, 0));
   return templates;
}

static const char *const *convert_strings(block **memory, value list, size_t *n)
{
   *n = list_length(list);
   const char **strings = allocate(memory, *n * sizeof *strings);
   for (size_t i = 0; list != Val_emptylist; list = Field(list, 1), ++i)
      strings[i] = copy_string(memory, Field(list, 0));
   return strings;
}

/* The constructors of Plan.step with arguments, in declaration order. The one
   without, Fresh_name, is an immediate value. */
enum {
   TAG_ALIAS,
   TAG_REAL_VAR,
   TAG_CATEGORY,
   TAG_CREATE
};

static void convert_step(block **memory, value v, roofit_factory_step *step)
{
   memset(step, 0, sizeof *step);
   if (Is_long(v)) {
      step->kind = ROOFIT_FACTORY_FRESH_NAME;
      return;
   }
   switch (Tag_val(v)) {
   case TAG_ALIAS: /* { alias; target } */
      step->kind = ROOFIT_FACTORY_ALIAS;
      step->name = copy_string(memory, Field(v, 0));
      step->class_name = copy_string(memory, Field(v, 1));
      break;
   case TAG_REAL_VAR: /* { name; values } */
   case TAG_CATEGORY: /* { name; states } */
      step->kind = Tag_val(v) == TAG_REAL_VAR ? ROOFIT_FACTORY_REAL_VAR : ROOFIT_FACTORY_CATEGORY;
      step->name = copy_string(memory, Field(v, 0));
      step->values = convert_strings(memory, Field(v, 1), &step->n_values);
      break;
   case TAG_CREATE: /* { cls; instance; args; context } */
      step->kind = ROOFIT_FACTORY_CREATE;
      step->class_name = copy_string(memory, Field(v, 0));
      step->instance = convert_template(memory, Field(v, 1));
      step->args = convert_templates(memory, Field(v, 2), &step->n_args);
      if (Is_block(Field(v, 3))) {
         roofit_factory_template *context = allocate(memory, sizeof *context);
         *context = convert_template(memory, Field(Field(v, 3), 0));
         step->context = context;
      }
      break;
   }
}

static const value *lower_closure;

/* Needs the runtime lock. Nothing in here allocates on the OCaml heap after
   the callback returns, so the values we read can't move. */
static roofit_factory_plan *lower_locked(const char *expr, const char *prefix, int toplevel)
{
   CAMLparam0();
   CAMLlocal3(expr_v, prefix_v, plan_v);
   block *memory = NULL;
   roofit_factory_plan *plan = allocate(&memory, sizeof *plan);
   memset(plan, 0, sizeof *plan);

   expr_v = caml_copy_string(expr);
   prefix_v = prefix ? caml_alloc_some(caml_copy_string(prefix)) : Val_none;
   /* (Plan.t, string) result, from Plan.of_string */
   value result = caml_callback3_exn(*lower_closure, expr_v, prefix_v, Val_bool(toplevel));

   if (Is_exception_result(result)) {
      char *msg = caml_format_exception(Extract_exception(result));
      plan->error = copy_cstring(&memory, msg, strlen(msg));
      caml_stat_free(msg);
   } else if (Tag_val(result) == 1) { /* Error msg */
      plan->error = copy_string(&memory, Field(result, 0));
   } else { /* Ok { steps; result } */
      plan_v = Field(result, 0);
      value steps = Field(plan_v, 0);
      plan->n_steps = Wosize_val(steps);
      roofit_factory_step *converted = allocate(&memory, plan->n_steps * sizeof *converted);
      for (size_t i = 0; i < plan->n_steps; ++i)
         convert_step(&memory, Field(steps, i), &converted[i]);
      plan->steps = converted;
      plan->result = convert_template(&memory, Field(plan_v, 1));
   }
   plan->memory = memory;
   CAMLreturnT(roofit_factory_plan *, plan);
}

/* Threads other than the one that started the runtime register with it on
   their first call, and unregister when they exit. */
static pthread_once_t runtime_once = PTHREAD_ONCE_INIT;
static pthread_key_t registered_thread;
static _Thread_local int known_to_runtime;

static void unregister_thread(void *unused)
{
   (void)unused;
   caml_c_thread_unregister();
}

static void start_runtime(void)
{
   static char name[] = "roofit_factory";
   static char *argv[] = {name, NULL};
   caml_startup(argv);
   lower_closure = caml_named_value("roofit_factory_lower");
   pthread_key_create(&registered_thread, unregister_thread);
   known_to_runtime = 1;
   caml_release_runtime_system();
}

roofit_factory_plan *roofit_factory_lower(const char *expr, const char *autoname_prefix, int toplevel)
{
   pthread_once(&runtime_once, start_runtime);
   if (!known_to_runtime) {
      caml_c_thread_register();
      pthread_setspecific(registered_thread, &known_to_runtime);
      known_to_runtime = 1;
   }
   caml_acquire_runtime_system();
   roofit_factory_plan *plan = lower_locked(expr, autoname_prefix, toplevel);
   caml_release_runtime_system();
   return plan;
}

void roofit_factory_plan_free(roofit_factory_plan *plan)
{
   if (plan == NULL)
      return;
   block *b = plan->memory;
   while (b != NULL) {
      block *next = b->next;
      free(b);
      b = next;
   }
}
