/* MiniMOD  1.0 - A modular communication benchmark
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS).
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains
 * certain rights in this software. */

#include "kernel_jacobi_residual_2d.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>

#define DEBUG 0

typedef struct
{
  int id;
  int job_size;
  int proc_x;
  int proc_y;

  double** main_array;
  double** next_array;
  int halo_x;
  int halo_y;
  int iters;
  int threads;

  int parts_x;
  int parts_y;
  int part_y_thresh;
  std::atomic<int>* part_north_bins;
  std::atomic<int>* part_south_bins;

  double dx;
  double dx2;
  double dy;
  double dy2;
  double dt;
  double diff;

  int north_id;
  double* north_recv;
  double* north_send;
  int east_id;
  double* east_recv;
  double* east_send;
  int south_id;
  double* south_recv;
  double* south_send;
  int west_id;
  double* west_recv;
  double* west_send;

  double* prev_north_recv;
  double* prev_east_recv;
  double* prev_south_recv;
  double* prev_west_recv;

  double* thread_residuals;
  double final_residual;

  gran_request* gran_req;
  gran_request* prev_gran_req;
} kernel_jacobi_residual_2d_data;

static int kernel_jacobi_residual_2d_halo_x = 0;
static int kernel_jacobi_residual_2d_halo_y = 0;
static int kernel_jacobi_residual_2d_threads = 0;
static int kernel_jacobi_residual_2d_part_size = 0;
static int kernel_jacobi_residual_2d_iters = 100;

static void kernel_jacobi_residual_2d_free_state(kernel_jacobi_residual_2d_data* kernel_data)
{
  if(kernel_data == NULL) return;

  if(kernel_data->main_array != NULL)
  {
    for(int i = 0; i < kernel_data->halo_x; i++)
    {
      free(kernel_data->main_array[i]);
    }
    free(kernel_data->main_array);
  }

  if(kernel_data->next_array != NULL)
  {
    for(int i = 0; i < kernel_data->halo_x; i++)
    {
      free(kernel_data->next_array[i]);
    }
    free(kernel_data->next_array);
  }

  gran_stencil_finish(kernel_data->gran_req);
  gran_stencil_finish(kernel_data->prev_gran_req);

  free(kernel_data->north_send);
  free(kernel_data->east_send);
  free(kernel_data->south_send);
  free(kernel_data->west_send);
  free(kernel_data->part_north_bins);
  free(kernel_data->part_south_bins);
  free(kernel_data->thread_residuals);
  free(kernel_data);
}

int kernel_jacobi_residual_2d_parse_args(void* _data, int argc, char** argv)
{
  (void)_data;

  int c;
  int x = 0;
  int y = 0;
  int t = 0;
  int p = 0;
  int iters = 100;

  char** foobar = (char**)malloc(sizeof(char*) * (argc + 1));
  foobar[0] = (char*)"foo";
  for(int i = 1; i <= argc; ++i)
  {
    foobar[i] = argv[i - 1];
  }

  optind = 1;
  while((c = getopt(argc + 1, foobar, "x:y:t:p:i:")) != -1)
  {
    switch(c)
    {
      case 'x':
        x = atoi(optarg);
        break;
      case 'y':
        y = atoi(optarg);
        break;
      case 't':
        t = atoi(optarg);
        break;
      case 'p':
        p = atoi(optarg);
        break;
      case 'i':
        iters = atoi(optarg);
        break;
      case '?':
        printf("Unknown command line argument (%c)\n", c);
        free(foobar);
        return -1;
      default:
        printf("Kernel requires -x <halo_x> -y <halo_y> -t <threads> -p <part_size> [-i <iterations>]\n");
        free(foobar);
        return -1;
    }
  }

  free(foobar);

  if(x <= 0)
  {
    printf("ERROR: no halo_x value provided, or value is 0 (use -x option)\n");
    return -1;
  }
  if(y <= 0)
  {
    printf("ERROR: no halo_y value provided, or value is 0 (use -y option)\n");
    return -1;
  }
  if(t <= 0)
  {
    printf("ERROR: no thread count provided, or value is 0 (use -t option)\n");
    return -1;
  }
  if(p <= 0)
  {
    printf("ERROR: no part size provided, or value is 0 (use -p option)\n");
    return -1;
  }
  if(iters <= 0)
  {
    printf("ERROR: iterations must be greater than 0 (use -i option)\n");
    return -1;
  }

  kernel_jacobi_residual_2d_halo_x = x;
  kernel_jacobi_residual_2d_halo_y = y;
  kernel_jacobi_residual_2d_threads = t;
  kernel_jacobi_residual_2d_part_size = p;
  kernel_jacobi_residual_2d_iters = iters;

  return 0;
}

void kernel_jacobi_residual_2d_print_matrix(kernel_jacobi_residual_2d_data* kernel_data)
{
  for(int i = 0; i < kernel_data->job_size; i++)
  {
    if(kernel_data->id == i)
    {
      for(int j = 0; j < kernel_data->halo_x; j++)
      {
        for(int k = 0; k < kernel_data->halo_y; k++)
        {
          printf("%.0f ", kernel_data->main_array[j][k] / 10);
        }
        printf("\n");
      }
    }
    comm_barrier();
  }
}

int kernel_jacobi_residual_2d_process_map(int num_procs, int* x, int* y)
{
  int best = 1;
  int i;
  for(i = 1; i < num_procs / i; i++)
  {
    if(num_procs % i == 0)
    {
      best = i;
    }
  }
  if(i == num_procs / i && num_procs % i == 0) best = i;
  *x = num_procs / best;
  *y = best;
  return 0;
}

int kernel_jacobi_residual_2d_init(void** kernel_data, int id, int job_size)
{
  kernel_jacobi_residual_2d_data* new_data =
    (kernel_jacobi_residual_2d_data*)calloc(1, sizeof(kernel_jacobi_residual_2d_data));
  if(new_data == NULL) return -1;

  new_data->id = id;
  new_data->job_size = job_size;
  new_data->iters = kernel_jacobi_residual_2d_iters;
  new_data->threads = kernel_jacobi_residual_2d_threads;
  new_data->halo_x = kernel_jacobi_residual_2d_halo_x;
  new_data->halo_y = kernel_jacobi_residual_2d_halo_y;

  kernel_jacobi_residual_2d_process_map(job_size, &new_data->proc_x, &new_data->proc_y);
  if(id == 0)
  {
    printf("For job of size %d we will use a process map of %d x %d\n", job_size, new_data->proc_x, new_data->proc_y);
    printf("halo_x      : %d\n", new_data->halo_x);
    printf("halo_y      : %d\n", new_data->halo_y);
    printf("threads     : %d\n", new_data->threads);
    printf("iterations  : %d\n", new_data->iters);
  }

  if(id < new_data->proc_x)
    new_data->north_id = -1;
  else
    new_data->north_id = id - new_data->proc_x;

  if(id % new_data->proc_x == new_data->proc_x - 1)
    new_data->east_id = -1;
  else
    new_data->east_id = id + 1;

  if(id % new_data->proc_x == 0)
    new_data->west_id = -1;
  else
    new_data->west_id = id - 1;

  if(id / new_data->proc_x == new_data->proc_y - 1)
    new_data->south_id = -1;
  else
    new_data->south_id = id + new_data->proc_x;

  if(new_data->halo_x % kernel_jacobi_residual_2d_part_size != 0)
  {
    printf("Error: halo_x doesn't divide evenly into part size\n");
    kernel_jacobi_residual_2d_free_state(new_data);
    return -1;
  }
  if(new_data->halo_y % kernel_jacobi_residual_2d_part_size != 0)
  {
    printf("Error: halo_y doesn't divide evenly into part size\n");
    kernel_jacobi_residual_2d_free_state(new_data);
    return -1;
  }

  new_data->parts_x = new_data->halo_x / kernel_jacobi_residual_2d_part_size;
  new_data->parts_y = new_data->halo_y / kernel_jacobi_residual_2d_part_size;
  new_data->part_y_thresh = kernel_jacobi_residual_2d_part_size;
  new_data->part_south_bins = (std::atomic<int>*)calloc(new_data->parts_y, sizeof(std::atomic<int>));
  new_data->part_north_bins = (std::atomic<int>*)calloc(new_data->parts_y, sizeof(std::atomic<int>));
  new_data->thread_residuals = (double*)calloc(new_data->threads, sizeof(double));

  if(new_data->part_south_bins == NULL || new_data->part_north_bins == NULL || new_data->thread_residuals == NULL)
  {
    kernel_jacobi_residual_2d_free_state(new_data);
    return -1;
  }

  double width = 10.0;
  double height = 10.0;
  new_data->dx = width / new_data->halo_x;
  new_data->dx2 = new_data->dx * new_data->dx;
  new_data->dy = height / new_data->halo_y;
  new_data->dy2 = new_data->dy * new_data->dy;
  new_data->diff = 4.0;
  new_data->dt = new_data->dx2 * new_data->dy2 /
                 (2 * new_data->diff * (new_data->dx2 + new_data->dy2));

  new_data->main_array = (double**)calloc(new_data->halo_x, sizeof(double*));
  new_data->next_array = (double**)calloc(new_data->halo_x, sizeof(double*));
  if(new_data->main_array == NULL || new_data->next_array == NULL)
  {
    kernel_jacobi_residual_2d_free_state(new_data);
    return -1;
  }

  for(int i = 0; i < new_data->halo_x; i++)
  {
    new_data->main_array[i] = (double*)calloc(new_data->halo_y, sizeof(double));
    new_data->next_array[i] = (double*)calloc(new_data->halo_y, sizeof(double));
    if(new_data->main_array[i] == NULL || new_data->next_array[i] == NULL)
    {
      kernel_jacobi_residual_2d_free_state(new_data);
      return -1;
    }
  }

  new_data->north_send = (double*)calloc(new_data->halo_y, sizeof(double));
  new_data->east_send = (double*)calloc(new_data->halo_x, sizeof(double));
  new_data->south_send = (double*)calloc(new_data->halo_y, sizeof(double));
  new_data->west_send = (double*)calloc(new_data->halo_x, sizeof(double));
  if(new_data->north_send == NULL || new_data->east_send == NULL ||
     new_data->south_send == NULL || new_data->west_send == NULL)
  {
    kernel_jacobi_residual_2d_free_state(new_data);
    return -1;
  }

  int cool = 300;
  int hot = 500;
  int r = 2;
  int r2 = r * r;
  int cx = 2;
  int cy = 2;

  for(int i = 0; i < new_data->halo_x; i++)
  {
    for(int j = 0; j < new_data->halo_y; j++)
    {
      double dx = i * new_data->dx - cx;
      double dy = j * new_data->dy - cy;
      double dist2 = dx * dx + dy * dy;
      new_data->main_array[i][j] = (dist2 < r2) ? hot : cool;
      new_data->next_array[i][j] = new_data->main_array[i][j];
    }
  }

  if(DEBUG) kernel_jacobi_residual_2d_print_matrix(new_data);

  void** recv_bufs[4] = {
    (void**)&new_data->north_recv,
    (void**)&new_data->east_recv,
    (void**)&new_data->south_recv,
    (void**)&new_data->west_recv
  };
  void** prev_recv_bufs[4] = {
    (void**)&new_data->prev_north_recv,
    (void**)&new_data->prev_east_recv,
    (void**)&new_data->prev_south_recv,
    (void**)&new_data->prev_west_recv
  };
  void* send_bufs[4] = {
    (void*)new_data->south_send,
    (void*)new_data->west_send,
    (void*)new_data->north_send,
    (void*)new_data->east_send
  };
  int recv_ids[4] = {
    new_data->north_id,
    new_data->east_id,
    new_data->south_id,
    new_data->west_id
  };
  int send_ids[4] = {
    new_data->south_id,
    new_data->west_id,
    new_data->north_id,
    new_data->east_id
  };
  int num_entries[4] = {
    new_data->parts_y,
    new_data->parts_x,
    new_data->parts_y,
    new_data->parts_x
  };
  int entry_sizes[4] = {
    kernel_jacobi_residual_2d_part_size * (int)sizeof(double),
    kernel_jacobi_residual_2d_part_size * (int)sizeof(double),
    kernel_jacobi_residual_2d_part_size * (int)sizeof(double),
    kernel_jacobi_residual_2d_part_size * (int)sizeof(double)
  };

  int err = gran_stencil_init(&new_data->gran_req, recv_bufs, send_bufs, recv_ids, send_ids, num_entries, entry_sizes, 4);
  if(err)
  {
    kernel_jacobi_residual_2d_free_state(new_data);
    return err;
  }

  err = gran_stencil_init(&new_data->prev_gran_req, prev_recv_bufs, send_bufs, recv_ids, send_ids, num_entries, entry_sizes, 4);
  if(err)
  {
    kernel_jacobi_residual_2d_free_state(new_data);
    return err;
  }

  for(int j = 0; j < new_data->halo_y; j++)
  {
    new_data->prev_north_recv[j] = new_data->main_array[new_data->halo_x - 1][j];
    new_data->prev_south_recv[j] = new_data->main_array[0][j];
  }

  for(int i = 0; i < new_data->halo_x; i++)
  {
    new_data->prev_east_recv[i] = new_data->main_array[i][0];
    new_data->prev_west_recv[i] = new_data->main_array[i][new_data->halo_y - 1];
  }

  *kernel_data = new_data;
  return 0;
}

typedef struct
{
  kernel_jacobi_residual_2d_data* kernel_data;
} kernel_jacobi_residual_2d_args;

int kernel_jacobi_residual_2d_func(int thread_num, int num_threads, void* args)
{
  kernel_jacobi_residual_2d_args* kernel_args = (kernel_jacobi_residual_2d_args*)args;
  kernel_jacobi_residual_2d_data* kernel_data = kernel_args->kernel_data;
  double local_residual = 0.0;

  for(int i = thread_num; i < kernel_data->halo_x; i += num_threads)
  {
    for(int j = 0; j < kernel_data->halo_y; j++)
    {
      int north_ready = 0;
      int east_ready = 0;
      int south_ready = 0;
      int west_ready = 0;
      double uxx = 0.0;
      double uyy = 0.0;
      double current = kernel_data->main_array[i][j];

      if(i == 0)
      {
        if(kernel_data->north_id != -1)
        {
          uxx += kernel_data->prev_north_recv[j] - current;
          north_ready = 1;
        }
      }
      else
      {
        uxx += kernel_data->main_array[i - 1][j] - current;
      }

      if(j == kernel_data->halo_y - 1)
      {
        if(kernel_data->east_id != -1)
        {
          uyy += kernel_data->prev_east_recv[i] - current;
          east_ready = 1;
        }
      }
      else
      {
        uyy += kernel_data->main_array[i][j + 1] - current;
      }

      if(i == kernel_data->halo_x - 1)
      {
        if(kernel_data->south_id != -1)
        {
          uxx += kernel_data->prev_south_recv[j] - current;
          south_ready = 1;
        }
      }
      else
      {
        uxx += kernel_data->main_array[i + 1][j] - current;
      }

      if(j == 0)
      {
        if(kernel_data->west_id != -1)
        {
          uyy += kernel_data->prev_west_recv[i] - current;
          west_ready = 1;
        }
      }
      else
      {
        uyy += kernel_data->main_array[i][j - 1] - current;
      }

      uxx = uxx / kernel_data->dx2;
      uyy = uyy / kernel_data->dy2;
      double next = current + kernel_data->dt * kernel_data->diff * (uxx + uyy);
      kernel_data->next_array[i][j] = next;

      double delta = next - current;
      local_residual += delta * delta;

      if(north_ready)
      {
        kernel_data->north_send[j] = next;
        int my_bin = j / kernel_jacobi_residual_2d_part_size;
        int my_num = ++(kernel_data->part_north_bins[my_bin]);
        if(my_num == kernel_data->part_y_thresh)
        {
          gran_stencil_ready(kernel_data->gran_req, 2, my_bin);
        }
      }
      if(east_ready)
      {
        kernel_data->east_send[i] = next;
        if(0 == (i + 1) % kernel_jacobi_residual_2d_part_size)
        {
          gran_stencil_ready(kernel_data->gran_req, 3, i / kernel_jacobi_residual_2d_part_size);
        }
      }
      if(south_ready)
      {
        kernel_data->south_send[j] = next;
        int my_bin = j / kernel_jacobi_residual_2d_part_size;
        int my_num = ++(kernel_data->part_south_bins[my_bin]);
        if(my_num == kernel_data->part_y_thresh)
        {
          gran_stencil_ready(kernel_data->gran_req, 0, my_bin);
        }
      }
      if(west_ready)
      {
        kernel_data->west_send[i] = next;
        if(0 == (i + 1) % kernel_jacobi_residual_2d_part_size)
        {
          gran_stencil_ready(kernel_data->gran_req, 1, i / kernel_jacobi_residual_2d_part_size);
        }
      }
    }
  }

  kernel_data->thread_residuals[thread_num] = local_residual;
  return 0;
}

int kernel_jacobi_residual_2d_run(void* _kernel_data)
{
  kernel_jacobi_residual_2d_data* kernel_data = (kernel_jacobi_residual_2d_data*)_kernel_data;
  kernel_jacobi_residual_2d_args* args =
    (kernel_jacobi_residual_2d_args*)malloc(sizeof(kernel_jacobi_residual_2d_args));
  if(args == NULL) return -1;

  comm_barrier();
  if(kernel_data->id == 0) printf("Starting jacobi residual computation\n");

  std::chrono::steady_clock::time_point t_start = std::chrono::steady_clock::now();
  std::chrono::duration<double> t_comm = std::chrono::steady_clock::duration::zero();

  threads_request* t_req = NULL;
  int err = threads_init(&t_req, kernel_data->threads);
  if(err)
  {
    free(args);
    return err;
  }

  args->kernel_data = kernel_data;
  kernel_data->final_residual = 0.0;

  for(int t = 0; t < kernel_data->iters; t++)
  {
    err = gran_stencil_start(kernel_data->gran_req);
    if(err) break;

    for(int i = 0; i < kernel_data->parts_y; i++)
    {
      kernel_data->part_north_bins[i] = 0;
      kernel_data->part_south_bins[i] = 0;
    }
    for(int i = 0; i < kernel_data->threads; i++)
    {
      kernel_data->thread_residuals[i] = 0.0;
    }

    err = threads_run(t_req, &kernel_jacobi_residual_2d_func, args);
    if(err) break;

    double** swap = kernel_data->next_array;
    kernel_data->next_array = kernel_data->main_array;
    kernel_data->main_array = swap;

    if(DEBUG) kernel_jacobi_residual_2d_print_matrix(kernel_data);

    std::chrono::steady_clock::time_point t_comm_start = std::chrono::steady_clock::now();

    err = gran_stencil_end(kernel_data->gran_req);
    if(err) break;

    double* buff_swp = kernel_data->prev_north_recv;
    kernel_data->prev_north_recv = kernel_data->north_recv;
    kernel_data->north_recv = buff_swp;

    buff_swp = kernel_data->prev_south_recv;
    kernel_data->prev_south_recv = kernel_data->south_recv;
    kernel_data->south_recv = buff_swp;

    buff_swp = kernel_data->prev_east_recv;
    kernel_data->prev_east_recv = kernel_data->east_recv;
    kernel_data->east_recv = buff_swp;

    buff_swp = kernel_data->prev_west_recv;
    kernel_data->prev_west_recv = kernel_data->west_recv;
    kernel_data->west_recv = buff_swp;

    gran_request* gran_swap = kernel_data->prev_gran_req;
    kernel_data->prev_gran_req = kernel_data->gran_req;
    kernel_data->gran_req = gran_swap;

    double local_residual = 0.0;
    for(int i = 0; i < kernel_data->threads; i++)
    {
      local_residual += kernel_data->thread_residuals[i];
    }

    double global_residual_sq = 0.0;
    err = comm_allreduce(&local_residual, &global_residual_sq, 1, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_SUM);
    if(err) break;

    kernel_data->final_residual = std::sqrt(global_residual_sq);
    std::chrono::steady_clock::time_point t_comm_end = std::chrono::steady_clock::now();
    t_comm += std::chrono::duration_cast<std::chrono::duration<double>>(t_comm_end - t_comm_start);
  }

  if(err == 0 && kernel_data->id == 0) printf("finished jacobi residual computation\n");

  double local_total_time =
    std::chrono::duration_cast<std::chrono::duration<double>>(std::chrono::steady_clock::now() - t_start).count();
  double max_total_time = 0.0;
  double local_comm_time = t_comm.count();
  double max_comm_time = 0.0;

  if(err == 0)
  {
    err = comm_allreduce(&local_total_time, &max_total_time, 1, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_MAX);
  }
  if(err == 0)
  {
    err = comm_allreduce(&local_comm_time, &max_comm_time, 1, COMM_DATATYPE_DOUBLE, COMM_REDUCE_OP_MAX);
  }

  int clean_err = threads_clean(t_req);
  free(args);

  if(err) return err;
  if(clean_err) return clean_err;

  if(kernel_data->id == 0)
  {
    printf("JACOBI_RESIDUAL_2D per-node-halo_x: %d per-node-halo_y: %d iterations: %d final_residual_l2: %.5e total_time_max: %.5e secs sync_comm_time_max: %.5e secs\n",
           kernel_data->halo_x,
           kernel_data->halo_y,
           kernel_data->iters,
           kernel_data->final_residual,
           max_total_time,
           max_comm_time);
    fflush(stdout);
  }

  return 0;
}

int kernel_jacobi_residual_2d_clean(void* _kernel_data)
{
  kernel_jacobi_residual_2d_free_state((kernel_jacobi_residual_2d_data*)_kernel_data);
  return 0;
}

int kernel_jacobi_residual_2d_load(kernelfuncs* funcs)
{
  funcs->init = &kernel_jacobi_residual_2d_init;
  funcs->parse_args = &kernel_jacobi_residual_2d_parse_args;
  funcs->run = &kernel_jacobi_residual_2d_run;
  funcs->clean = &kernel_jacobi_residual_2d_clean;
  return 0;
}
