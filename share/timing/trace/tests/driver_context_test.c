/* Verify that a Fortran driver callback publishes context to a pthread. */
#include "../trace.h"
#include <pthread.h>

typedef struct {
  int component;
  int64_t parent;
  int result;
} driver_expectation;

static void *check_snapshot(void *argument)
{
  driver_expectation *expected = argument;
  trace_context context;
  expected->result = trace_context_snapshot(&context);
  if (context.component_id != expected->component || context.parent_id != expected->parent ||
      !(context.flags & TRACE_CONTEXT_INHERITED) || (context.flags & TRACE_CONTEXT_UNKNOWN))
    expected->result = -1;
  return NULL;
}

int check_driver_worker_context(int component, int64_t parent)
{
  driver_expectation expected = {component, parent, -1};
  pthread_t thread;
  if (pthread_create(&thread, NULL, check_snapshot, &expected)) return -1;
  if (pthread_join(thread, NULL)) return -1;
  return expected.result;
}
