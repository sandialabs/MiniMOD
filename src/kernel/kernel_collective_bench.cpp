/* MiniMOD  1.0 - A modular communication benchmark
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS).
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains
 * certain rights in this software. */

#include "kernel_collective_bench.h"
#include <string.h>
#include <sys/stat.h>
#include <ctime>


#define DEBUG 0
#define WRITE 1
#define TIMING 1
#define WINDOW 1
#define STENCIL 0

/*
 * Please note the naming convetion of <module_type>_<module_name>_<function_name>:
 * when building a new module please follow this naming convetion to avoid conflicts.
 */

static int kernel_collective_bench_iters = 10000;
static int kernel_collective_bench_verify = 0;
static int kernel_collective_bench_min_exp = 0;
static int kernel_collective_bench_max_exp = 20;

typedef struct
{
  int iters;
  int verify;
  int min_exp;
  int max_exp;
} kernel_collective_bench_data;

static void kernel_collective_bench_reset_defaults()
{
  kernel_collective_bench_iters = 10000;
  kernel_collective_bench_verify = 0;
  kernel_collective_bench_min_exp = 0;
  kernel_collective_bench_max_exp = 20;
}

static void kernel_collective_bench_print_usage()
{
  printf("collective_bench options:\n");
  printf("  --iters <n>      Number of iterations per collective size (default: 10000)\n");
  printf("  --min-exp <n>    Minimum exponent for tested message sizes (default: 0)\n");
  printf("  --max-exp <n>    Maximum exponent window parameter (default: 20)\n");
  printf("  --verify         Enable correctness checking\n");
}

int kernel_collective_bench_parse_args(void* _data, int argc, char** argv)
{
  (void)_data;
  kernel_collective_bench_reset_defaults();

  for(int i = 0; i < argc; i++)
  {
    if(strcmp(argv[i], "--iters") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --iters requires a value\n");
        return -1;
      }
      kernel_collective_bench_iters = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--min-exp") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --min-exp requires a value\n");
        return -1;
      }
      kernel_collective_bench_min_exp = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--max-exp") == 0)
    {
      if(i + 1 >= argc)
      {
        printf("Error: --max-exp requires a value\n");
        return -1;
      }
      kernel_collective_bench_max_exp = atoi(argv[++i]);
    }
    else if(strcmp(argv[i], "--verify") == 0)
    {
      kernel_collective_bench_verify = 1;
    }
    else if(strcmp(argv[i], "--help") == 0)
    {
      kernel_collective_bench_print_usage();
      return -1;
    }
    else
    {
      printf("Error: unknown collective_bench option '%s'\n", argv[i]);
      kernel_collective_bench_print_usage();
      return -1;
    }
  }

  if(kernel_collective_bench_iters <= 0)
  {
    printf("Error: --iters must be positive\n");
    return -1;
  }
  if(kernel_collective_bench_min_exp < 0)
  {
    printf("Error: --min-exp must be non-negative\n");
    return -1;
  }
  if(kernel_collective_bench_max_exp <= 0)
  {
    printf("Error: --max-exp must be positive\n");
    return -1;
  }
  if(kernel_collective_bench_max_exp < kernel_collective_bench_min_exp)
  {
    printf("Error: --max-exp must be greater than or equal to --min-exp\n");
    return -1;
  }

  return 0;
}

int kernel_collective_bench_init(void** kernel_data, int id, int job_size)
{
  (void)id;
  (void)job_size;

  kernel_collective_bench_data* data = (kernel_collective_bench_data*) malloc(sizeof(kernel_collective_bench_data));
  if(data == NULL) return -4;

  data->iters = kernel_collective_bench_iters;
  data->verify = kernel_collective_bench_verify;
  data->min_exp = kernel_collective_bench_min_exp;
  data->max_exp = kernel_collective_bench_max_exp;

  *kernel_data = data;
  return 0;
}

int kernel_collective_bench_run(void* _kernel_data)
{
  kernel_collective_bench_data* kernel_data = (kernel_collective_bench_data*) _kernel_data;

  int iters  = kernel_data->iters;
  int verify = kernel_data->verify;

  int max_exp = kernel_data->max_exp;
  int min_exp = kernel_data->min_exp;

  int max_size = 2;
  int min_size = 2;

  for(int i = 0; i < max_exp; i++) max_size *= 2;

  if(min_exp == 0) min_size = 1;
  else for(int i = 0; i < min_exp; i++) min_size *= 2;

  long* recv_buf = (long*) malloc(sizeof(long) * max_size);
  long* send_buf = (long*) malloc(sizeof(long) * max_size);
  if(send_buf == NULL || recv_buf == NULL)
  {
    free(send_buf);
    free(recv_buf);
    return -4;
  }

  int me = -1;
  comm_get_id(&me);

  int world = -1;
  comm_get_job_size(&world);

  int* gather_recv_buf = (int*) malloc(sizeof(int) * max_size * world);
  if(gather_recv_buf == NULL)
  {
    free(send_buf);
    free(recv_buf);
    return -4;
  }

  if(me == 0)
  {
    printf("Starting MiniMod Collective Benchmark Tests\n");
    printf("Running for %d iterations ", iters);
    if(verify)
    {
      printf("with correctness verification ");
    }
    printf("from 2^%d elements to 2^%d elements (max_size=%d) ", min_exp, max_exp, max_size);
    printf("over %d processes\n", world);

    printf("\n\nBegining barrier test\n");
  }

  std::clock_t t_start;
  if(me == 0) t_start = std::clock();
  for(int i = 0; i < iters; i++)
  {
    comm_barrier();
  }
  double t_total;
  if(me == 0)
  {
    t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
    printf("Barrier - Total time: %.5e Per call: %.5e\n", t_total, t_total/iters);
  }

  for(int i = 0; i < max_size; i++)
  {
    ((int*)send_buf)[i] = me;
    ((int*)recv_buf)[i] = 0;
  }

  int size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      int turn = i % world;
      if(turn == me)
      {
        comm_broadcast(send_buf, size, COMM_DATATYPE_INT, turn);
      }
      else
      {
        comm_broadcast(recv_buf, size, COMM_DATATYPE_INT, turn);
      }
      if(verify && turn != me)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((int*)recv_buf)[k] != turn)
            {
              printf("Error! Expected value %d recived value %d. Element %d collective size %d\n", turn, ((int*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((int*)recv_buf)[k] != 0)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %d. Element %d collective size %d\n", 0, turn, ((int*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("Broadcast - Type: int Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 4, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((float*)send_buf)[i] = me;
    ((float*)recv_buf)[i] = 0;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      int turn = i % world;
      if(turn == me)
      {
        comm_broadcast(send_buf, size, COMM_DATATYPE_FLOAT, turn);
      }
      else
      {
        comm_broadcast(recv_buf, size, COMM_DATATYPE_FLOAT, turn);
      }
      if(verify && turn != me)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((float*)recv_buf)[k] != turn)
            {
              printf("Error! Expected value %d recived value %f. Element %d collective size %d\n", turn, ((float*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((float*)recv_buf)[k] != 0)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %f. Element %d collective size %d\n", 0, turn, ((float*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("Broadcast - Type: float Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 4, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((double*)send_buf)[i] = me;
    ((double*)recv_buf)[i] = 0;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      int turn = i % world;
      if(turn == me)
      {
        comm_broadcast(send_buf, size, COMM_DATATYPE_DOUBLE, turn);
      }
      else
      {
        comm_broadcast(recv_buf, size, COMM_DATATYPE_DOUBLE, turn);
      }
      if(verify && turn != me)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((double*)recv_buf)[k] != turn)
            {
              printf("Error! Expected value %d recived value %f. Element %d collective size %d\n", turn, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((double*)recv_buf)[k] != 0)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %f. Element %d collective size %d\n", 0, turn, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("Broadcast - Type: double Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 8, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((double*)send_buf)[i] = ((me + i) % world);
    ((double*)recv_buf)[i] = -1;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      comm_allreduce(send_buf, recv_buf, size, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_MAX);
      if(verify)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((double*)recv_buf)[k] != world - 1)
            {
              printf("Error! Expected value %d recived value %f. Element %d collective size %d\n", world - 1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((double*)recv_buf)[k] != -1)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %f. Element %d collective size %d\n", 0, world - 1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("AllReduce - Op: MAX Type: double Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 8, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((double*)send_buf)[i] = -1 * ((me + i) % world);
    ((double*)recv_buf)[i] = 1;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      comm_allreduce(send_buf, recv_buf, size, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_MIN);
      if(verify)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((double*)recv_buf)[k] != 0 - (world - 1))
            {
              printf("Error! Expected value %d recived value %f. Element %d collective size %d\n", world - 1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((double*)recv_buf)[k] != 1)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %f. Element %d collective size %d\n", 0, world - 1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("AllReduce - Op: MIN Type: double Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 8, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((double*)send_buf)[i] = i;
    ((double*)recv_buf)[i] = 0;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      comm_allreduce(send_buf, recv_buf, size, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_SUM);
      if(verify)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            if(((double*)recv_buf)[k] != world * k)
            {
              printf("Error! Expected value %d recived value %f local value %f. Element %d collective size %d\n", world * k, ((double*)recv_buf)[k], ((double*)send_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((double*)recv_buf)[k] != 0)
            {
              printf("Error! Expected value %d (overwrite check sent values are %d) recived value %f. Element %d collective size %d\n", 0, world - 1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("AllReduce - Op: SUM Type: double Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 8, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((double*)send_buf)[i] = i + me;
    ((double*)recv_buf)[i] = -1;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      comm_reduce(send_buf, recv_buf, size, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_SUM, 0);
      if(verify && me == 0)
      {
        for(int k = 0; k < max_size; k++)
        {
          if(k < size)
          {
            double expected = (world * k) + (world * (world - 1) / 2.0);
            if(((double*)recv_buf)[k] != expected)
            {
              printf("Error! Expected value %f recived value %f. Element %d collective size %d\n", expected, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
          else
          {
            if(((double*)recv_buf)[k] != -1)
            {
              printf("Error! Expected value %d recived value %f. Element %d collective size %d\n", -1, ((double*)recv_buf)[k], k, size);
              exit(-1);
            }
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("Reduce - Op: SUM Type: double Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 8, t_total, t_total/iters);
    }
    size *= 2;
  }

  for(int i = 0; i < max_size; i++)
  {
    ((int*)send_buf)[i] = (me * max_size) + i;
  }
  for(int i = 0; i < max_size * world; i++)
  {
    gather_recv_buf[i] = -1;
  }

  size = min_size;
  for(int j = min_exp; j < max_exp; j++)
  {
    if(me == 0) t_start = std::clock();
    for(int i = 0; i < iters; i++)
    {
      comm_allgather(send_buf, size, COMM_DATATYPE_INT, gather_recv_buf, size, COMM_DATATYPE_INT);
      if(verify)
      {
        for(int rank = 0; rank < world; rank++)
        {
          for(int k = 0; k < size; k++)
          {
            int expected = (rank * max_size) + k;
            int index = (rank * size) + k;
            if(gather_recv_buf[index] != expected)
            {
              printf("Error! Expected value %d recived value %d. Rank %d element %d collective size %d\n", expected, gather_recv_buf[index], rank, k, size);
              exit(-1);
            }
          }
        }
        for(int k = world * size; k < world * max_size; k++)
        {
          if(gather_recv_buf[k] != -1)
          {
            printf("Error! Expected value %d recived value %d. Element %d collective size %d\n", -1, gather_recv_buf[k], k, size);
            exit(-1);
          }
        }
      }
    }
    if(me == 0)
    {
      t_total = (std::clock() - t_start)/(double) CLOCKS_PER_SEC;
      printf("AllGather - Type: int Size: %d bytes Total time: %.5e Per call: %.5e\n", size * 4, t_total, t_total/iters);
    }
    size *= 2;
  }

  free(gather_recv_buf);
  free(send_buf);
  free(recv_buf);

  return 0;
}

int kernel_collective_bench_clean(void* _kernel_data)
{
  free(_kernel_data);
  return 0;
}

int kernel_collective_bench_load(kernelfuncs* funcs)
{
  funcs->init  = &kernel_collective_bench_init;
  funcs->parse_args = &kernel_collective_bench_parse_args;
  funcs->run   = &kernel_collective_bench_run;
  funcs->clean = &kernel_collective_bench_clean;
  return 0;
}
