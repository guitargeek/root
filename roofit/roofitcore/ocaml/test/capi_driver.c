/* Calls the C interface from several threads, as RooFitCore might. */
#include "roofit_factory_capi.h"

#include <pthread.h>
#include <stdio.h>

static void print_template(const roofit_factory_template *t)
{
   for (size_t i = 0; i < t->n_fragments; ++i) {
      if (t->fragments[i].text)
         printf("%s", t->fragments[i].text);
      else
         printf("<%zu>", t->fragments[i].ref);
   }
}

static int lower_and_print(const char *expr)
{
   roofit_factory_plan *plan = roofit_factory_lower(expr, NULL, 1);
   if (plan->error) {
      printf("error: %s\n", plan->error);
   } else {
      for (size_t i = 0; i < plan->n_steps; ++i) {
         const roofit_factory_step *s = &plan->steps[i];
         printf("%zu kind=%d", i, (int)s->kind);
         if (s->name)
            printf(" name=%s", s->name);
         if (s->class_name)
            printf(" class=%s", s->class_name);
         for (size_t j = 0; j < s->n_values; ++j)
            printf(" value=%s", s->values[j]);
         if (s->kind == ROOFIT_FACTORY_CREATE) {
            printf(" instance=");
            print_template(&s->instance);
            for (size_t j = 0; j < s->n_args; ++j) {
               printf(" arg=");
               print_template(&s->args[j]);
            }
            if (s->context) {
               printf(" context=");
               print_template(s->context);
            }
         }
         printf("\n");
      }
      printf("result=");
      print_template(&plan->result);
      printf("\n");
   }
   int ok = plan->error == NULL;
   roofit_factory_plan_free(plan);
   return ok;
}

static void *worker(void *arg)
{
   (void)arg;
   int ok = 0;
   for (int i = 0; i < 1000; ++i) {
      roofit_factory_plan *plan = roofit_factory_lower("SUM::s(f[0.5]*Gaussian(x,m,s),Exponential(x,c[-1]))", NULL, 1);
      ok += plan->error == NULL && plan->n_steps == 5;
      roofit_factory_plan_free(plan);
   }
   return (void *)(long)ok;
}

int main(void)
{
   lower_and_print("SUM::s(f[0.5]*Gaussian(x,m,s),Exponential(x,c[-1]))");
   lower_and_print("Gaussian(x,Polynomial(y,{a0[1],a1[2]}),s[1])");
   lower_and_print("$Alias(Gaussian,G)");
   lower_and_print("Gaussian::g[x]");
   pthread_t threads[4];
   for (int i = 0; i < 4; ++i)
      pthread_create(&threads[i], NULL, worker, NULL);
   long total = 0;
   for (int i = 0; i < 4; ++i) {
      void *ok;
      pthread_join(threads[i], &ok);
      total += (long)ok;
   }
   printf("threads: %ld of 4000 calls ok\n", total);
   return total == 4000 ? 0 : 1;
}
