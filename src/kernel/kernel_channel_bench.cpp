/* MiniMOD  1.0 - A modular communication benchmark
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS).
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains
 * certain rights in this software. */

#include "kernel_channel_bench.h"
#include <string.h>
#include <sys/stat.h>
#include <ctime>


#define DEBUG 0
#define WRITE 1
#define TIMING 1
#define WINDOW 1
#define STENCIL 0

/*
 * Channel benchmark
 * This is a basic communication benchmark that communicates via the channel component.
 * It runs two tests. The first is a "fine grained" test that sends one element at a
 * time. The second is a "bulk" test that sends one large message.
 *
 * Please note the naming convetion of <module_type>_<module_name>_<function_name>:
 * when building a new module please follow this naming convetion to avoid conflicts.
 */

static int kernel_channel_bench_iters = 10;
static int kernel_channel_bench_verify = 1;
static int kernel_channel_bench_min_exp = 0;
static int kernel_channel_bench_max_exp = 16;

typedef struct {
  int iters;
  int verify;
  int min_exp;
  int max_exp;
} kernel_channel_bench_data;

static void kernel_channel_bench_reset_defaults()
{
  kernel_channel_bench_iters = 10;
  kernel_channel_bench_verify = 1;
  kernel_channel_bench_min_exp = 0;
  kernel_channel_bench_max_exp = 16;
}

static void kernel_channel_bench_print_usage()
{
  printf("channel_bench options:\n");
  printf("  --iters <n>      Number of iterations per message size (default: 10)\n");
  printf("  --min-exp <n>    Minimum exponent for tested element counts (default: 0)\n");
  printf("  --max-exp <n>    Maximum exponent window parameter (default: 16)\n");
  printf("  --verify         Enable correctness checking (default)\n");
  printf("  --no-verify      Disable correctness checking\n");
}

int kernel_channel_bench_parse_args(void* _data, int argc, char** argv)
{
  (void)_data;
  kernel_channel_bench_reset_defaults();

  for(int i = 0; i < argc; i++)
  {
    if(strcmp(argv[i], "--iters") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --iters requires a value\n");
        return -1;
      }
      kernel_channel_bench_iters = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--min-exp") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --min-exp requires a value\n");
        return -1;
      }
      kernel_channel_bench_min_exp = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--max-exp") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --max-exp requires a value\n");
        return -1;
      }
      kernel_channel_bench_max_exp = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--verify") == 0)
    {
      kernel_channel_bench_verify = 1;
    }
    else if(strcmp(argv[i], "--no-verify") == 0)
    {
      kernel_channel_bench_verify = 0;
    }
    else if(strcmp(argv[i], "--help") == 0)
    {
      kernel_channel_bench_print_usage();
      return -1;
    }
    else
    {
      printf("Error: unknown channel_bench option '%s'\n", argv[i]);
      kernel_channel_bench_print_usage();
      return -1;
    }
  }

  if(kernel_channel_bench_iters <= 0)
  {
    printf("Error: --iters must be positive\n");
    return -1;
  }
  if(kernel_channel_bench_min_exp < 0)
  {
    printf("Error: --min-exp must be non-negative\n");
    return -1;
  }
  if(kernel_channel_bench_max_exp < kernel_channel_bench_min_exp)
  {
    printf("Error: --max-exp must be greater than or equal to --min-exp\n");
    return -1;
  }

  return 0;
}

int kernel_channel_bench_init(void** kernel_data, int id, int job_size) {
  (void)id;
  (void)job_size;

  kernel_channel_bench_data* data = (kernel_channel_bench_data*) malloc(sizeof(kernel_channel_bench_data));
  if(data == NULL) return -4;

  data->iters = kernel_channel_bench_iters;
  data->verify = kernel_channel_bench_verify;
  data->min_exp = kernel_channel_bench_min_exp;
  data->max_exp = kernel_channel_bench_max_exp;

  *kernel_data = data;
  return 0;
}

int kernel_channel_bench_run(void* _kernel_data) {
    kernel_channel_bench_data* kernel_data = (kernel_channel_bench_data*) _kernel_data;

    int iters  = kernel_data->iters;
    int verify = kernel_data->verify;

    int max_exp = kernel_data->max_exp;
    int min_exp = kernel_data->min_exp;

    int max_size = 2;
    int min_size = 2;

    for(int i = 0; i < max_exp; i++) max_size *=2;

    if(min_exp == 0) min_size = 1;
    else for(int i = 0; i < min_exp; i++) min_size *=2;

    long* recv_buf = 0;
    long* send_buf = (long*) malloc(sizeof(long)*max_size);
    if(send_buf == NULL) return -4;

    int me = -1;
    comm_get_id(&me);

    int world = -1;
    comm_get_job_size(&world);

    if(me == 0) {
        printf("Starting MiniMod Channel Benchmark Tests\n");
        printf("Running for %d iterations ", iters);
        if(verify) {
            printf("with correctness verification ");
        }
        printf("from 2^%d elements to 2^%d elements (max_size=%d) ", min_exp, max_exp, max_size);
        printf("over %d processes\n", world);

    }

    if(me == 0) printf("Starting Fine Grained Test\n");

    for(int size = min_size; size <= max_size; size *= 2) {
        std::clock_t t_start;
        if(me == 0) t_start = std::clock();

        comm_request* comm_req = 0;
        comm_channel_init(&comm_req, (void**) &recv_buf, (void*)send_buf, (me + 1) % world, (me + world -1) % world, size, sizeof(long));
        for(int iter = 0; iter < iters; iter++) {
            if(verify) {
                for(int element = 0; element < size; element++) {
                    ((long*)send_buf)[element] = iter + element + me;
                }
            }

            comm_channel_start(comm_req);

            for(int element = 0; element < size; element++) {
                comm_channel_send(comm_req, element);
            }

            comm_channel_end(comm_req);

            if(verify) {
                for(int element = 0; element < size; element++) {
                    if(((long*)recv_buf)[element] != iter + element + (me + 1) % world) {
                        printf("Comm Error, output doesn't match expected\n");
                    }
                }
            }
        }
        comm_channel_finalize(comm_req);

        double t_total;
        if(me == 0) {
            t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
            printf("FINE_SEND size: %d time: %.5e Per call: %.5e\n", size, t_total, t_total/iters);
        }
    }

    if(me == 0) printf("Starting Bulk Test\n");

    for(int size = min_size; size <= max_size; size *= 2) {
        std::clock_t t_start;
        if(me == 0) t_start = std::clock();

        comm_request* comm_req = 0;
        comm_channel_init(&comm_req, (void**) &recv_buf, (void*)send_buf, (me + 1) % world, (me + world -1) % world, 1, size * sizeof(long));
        for(int iter = 0; iter < iters; iter++) {
            if(verify) {
                for(int element = 0; element < size; element++) {
                    ((long*)send_buf)[element] = iter + element + me;
                }
            }

            comm_channel_start(comm_req);

            comm_channel_send(comm_req, 0);

            comm_channel_end(comm_req);

            if(verify) {
                for(int element = 0; element < size; element++) {
                    if(((long*)recv_buf)[element] != iter + element + (me + 1) % world) {
                        printf("Comm Error, output doesn't match expected\n");
                    }
                }
            }
        }
        comm_channel_finalize(comm_req);

        double t_total;
        if(me == 0) {
            t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
            printf("BULK_SEND - size: %d time: %.5e Per call: %.5e\n", size, t_total, t_total/iters);
        }
    }

    free(send_buf);
    return 0;
}

int kernel_channel_bench_clean(void* _kernel_data) {
    free(_kernel_data);
    return 0;
}

int kernel_channel_bench_load(kernelfuncs* funcs) {
    funcs->init  = &kernel_channel_bench_init;
    funcs->parse_args = &kernel_channel_bench_parse_args;
    funcs->run   = &kernel_channel_bench_run;
    funcs->clean = &kernel_channel_bench_clean;
    return 0;
}
