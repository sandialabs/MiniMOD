/* MiniMOD  1.0 - A modular communication benchmark
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS).
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains
 * certain rights in this software. */

#include "kernel_heat_diffusion_3d.h"

#include <atomic>
#include <chrono>
#include <cmath>

#define DEBUG 0

typedef struct
{
  int id;
  int job_size;
  int proc_x;
  int proc_y;
  int proc_z;

  int halo_x;
  int halo_y;
  int halo_z;
  int iters;
  int threads;

  double* main_array;
  double* next_array;

  double dx;
  double dx2;
  double dy;
  double dy2;
  double dz;
  double dz2;
  double dt;
  double diff;

  int neg_x_id;
  int pos_x_id;
  int neg_y_id;
  int pos_y_id;
  int neg_z_id;
  int pos_z_id;

  double* neg_x_recv;
  double* pos_x_send;
  double* neg_y_recv;
  double* pos_y_send;
  double* neg_z_recv;
  double* pos_z_send;
  double* pos_x_recv;
  double* neg_x_send;
  double* pos_y_recv;
  double* neg_y_send;
  double* pos_z_recv;
  double* neg_z_send;

  double* prev_neg_x_recv;
  double* prev_pos_x_recv;
  double* prev_neg_y_recv;
  double* prev_pos_y_recv;
  double* prev_neg_z_recv;
  double* prev_pos_z_recv;

  int face_x_elems;
  int face_y_elems;
  int face_z_elems;
  int face_x_parts;
  int face_y_parts;
  int face_z_parts;

  std::atomic<int>* pos_x_bins;
  std::atomic<int>* neg_x_bins;
  std::atomic<int>* pos_y_bins;
  std::atomic<int>* neg_y_bins;
  std::atomic<int>* pos_z_bins;
  std::atomic<int>* neg_z_bins;

  gran_request* gran_req;
  gran_request* prev_gran_req;
} kernel_heat_diffusion_3d_data;

static int kernel_heat_diffusion_3d_halo_x = 0;
static int kernel_heat_diffusion_3d_halo_y = 0;
static int kernel_heat_diffusion_3d_halo_z = 0;
static int kernel_heat_diffusion_3d_threads = 0;
static int kernel_heat_diffusion_3d_part_size = 0;
static int kernel_heat_diffusion_3d_iters = 100;

static inline int kernel_heat_diffusion_3d_index(const kernel_heat_diffusion_3d_data* kernel_data, int x, int y, int z)
{
  return ((x * kernel_data->halo_y) + y) * kernel_data->halo_z + z;
}

static inline int kernel_heat_diffusion_3d_face_x_index(const kernel_heat_diffusion_3d_data* kernel_data, int y, int z)
{
  (void)kernel_data;
  return y * kernel_data->halo_z + z;
}

static inline int kernel_heat_diffusion_3d_face_y_index(const kernel_heat_diffusion_3d_data* kernel_data, int x, int z)
{
  (void)kernel_data;
  return x * kernel_data->halo_z + z;
}

static inline int kernel_heat_diffusion_3d_face_z_index(const kernel_heat_diffusion_3d_data* kernel_data, int x, int y)
{
  (void)kernel_data;
  return x * kernel_data->halo_y + y;
}

static void kernel_heat_diffusion_3d_free_state(kernel_heat_diffusion_3d_data* kernel_data)
{
  if(kernel_data == NULL) return;

  gran_stencil_finish(kernel_data->gran_req);
  gran_stencil_finish(kernel_data->prev_gran_req);

  free(kernel_data->main_array);
  free(kernel_data->next_array);

  free(kernel_data->pos_x_send);
  free(kernel_data->pos_y_send);
  free(kernel_data->pos_z_send);
  free(kernel_data->neg_x_send);
  free(kernel_data->neg_y_send);
  free(kernel_data->neg_z_send);

  free(kernel_data->pos_x_bins);
  free(kernel_data->neg_x_bins);
  free(kernel_data->pos_y_bins);
  free(kernel_data->neg_y_bins);
  free(kernel_data->pos_z_bins);
  free(kernel_data->neg_z_bins);

  free(kernel_data);
}

int kernel_heat_diffusion_3d_parse_args(void* _data, int argc, char** argv)
{
  (void)_data;

  int c;
  int x = 0;
  int y = 0;
  int z = 0;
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
  while((c = getopt(argc + 1, foobar, "x:y:z:t:p:i:")) != -1)
  {
    switch(c)
    {
      case 'x':
        x = atoi(optarg);
        break;
      case 'y':
        y = atoi(optarg);
        break;
      case 'z':
        z = atoi(optarg);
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
        printf("Kernel requires -x <halo_x> -y <halo_y> -z <halo_z> -t <threads> -p <part_size> [-i <iterations>]\n");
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
  if(z <= 0)
  {
    printf("ERROR: no halo_z value provided, or value is 0 (use -z option)\n");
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

  kernel_heat_diffusion_3d_halo_x = x;
  kernel_heat_diffusion_3d_halo_y = y;
  kernel_heat_diffusion_3d_halo_z = z;
  kernel_heat_diffusion_3d_threads = t;
  kernel_heat_diffusion_3d_part_size = p;
  kernel_heat_diffusion_3d_iters = iters;

  return 0;
}

void kernel_heat_diffusion_3d_print_slice(kernel_heat_diffusion_3d_data* kernel_data)
{
  for(int x = 0; x < kernel_data->halo_x; x++)
  {
    for(int y = 0; y < kernel_data->halo_y; y++)
    {
      int idx = kernel_heat_diffusion_3d_index(kernel_data, x, y, 0);
      printf("%.0f ", kernel_data->main_array[idx] / 10);
    }
    printf("\n");
  }
}

int kernel_heat_diffusion_3d_process_map(int num_procs, int* x, int* y, int* z)
{
  int best_x = num_procs;
  int best_y = 1;
  int best_z = 1;
  int best_score = num_procs + 2;

  for(int px = 1; px <= num_procs; px++)
  {
    if(num_procs % px != 0) continue;
    int rem = num_procs / px;
    for(int py = 1; py <= rem; py++)
    {
      if(rem % py != 0) continue;
      int pz = rem / py;
      int score = px + py + pz;
      if(score < best_score)
      {
        best_score = score;
        best_x = px;
        best_y = py;
        best_z = pz;
      }
    }
  }

  *x = best_x;
  *y = best_y;
  *z = best_z;
  return 0;
}

int kernel_heat_diffusion_3d_init(void** kernel_data, int id, int job_size)
{
  kernel_heat_diffusion_3d_data* new_data =
    (kernel_heat_diffusion_3d_data*)calloc(1, sizeof(kernel_heat_diffusion_3d_data));
  if(new_data == NULL) return -1;

  new_data->id = id;
  new_data->job_size = job_size;
  new_data->halo_x = kernel_heat_diffusion_3d_halo_x;
  new_data->halo_y = kernel_heat_diffusion_3d_halo_y;
  new_data->halo_z = kernel_heat_diffusion_3d_halo_z;
  new_data->threads = kernel_heat_diffusion_3d_threads;
  new_data->iters = kernel_heat_diffusion_3d_iters;

  kernel_heat_diffusion_3d_process_map(job_size, &new_data->proc_x, &new_data->proc_y, &new_data->proc_z);

  int coord_x = id % new_data->proc_x;
  int coord_y = (id / new_data->proc_x) % new_data->proc_y;
  int coord_z = id / (new_data->proc_x * new_data->proc_y);

  new_data->neg_x_id = (coord_x == 0) ? -1 : id - 1;
  new_data->pos_x_id = (coord_x == new_data->proc_x - 1) ? -1 : id + 1;
  new_data->neg_y_id = (coord_y == 0) ? -1 : id - new_data->proc_x;
  new_data->pos_y_id = (coord_y == new_data->proc_y - 1) ? -1 : id + new_data->proc_x;
  new_data->neg_z_id = (coord_z == 0) ? -1 : id - (new_data->proc_x * new_data->proc_y);
  new_data->pos_z_id = (coord_z == new_data->proc_z - 1) ? -1 : id + (new_data->proc_x * new_data->proc_y);

  if(id == 0)
  {
    printf("For job of size %d we will use a process map of %d x %d x %d\n", job_size, new_data->proc_x, new_data->proc_y, new_data->proc_z);
    printf("halo_x      : %d\n", new_data->halo_x);
    printf("halo_y      : %d\n", new_data->halo_y);
    printf("halo_z      : %d\n", new_data->halo_z);
    printf("threads     : %d\n", new_data->threads);
    printf("iterations  : %d\n", new_data->iters);
  }

  new_data->face_x_elems = new_data->halo_y * new_data->halo_z;
  new_data->face_y_elems = new_data->halo_x * new_data->halo_z;
  new_data->face_z_elems = new_data->halo_x * new_data->halo_y;

  if(new_data->face_x_elems % kernel_heat_diffusion_3d_part_size != 0 ||
     new_data->face_y_elems % kernel_heat_diffusion_3d_part_size != 0 ||
     new_data->face_z_elems % kernel_heat_diffusion_3d_part_size != 0)
  {
    printf("Error: every face size must divide evenly into part size\n");
    kernel_heat_diffusion_3d_free_state(new_data);
    return -1;
  }

  new_data->face_x_parts = new_data->face_x_elems / kernel_heat_diffusion_3d_part_size;
  new_data->face_y_parts = new_data->face_y_elems / kernel_heat_diffusion_3d_part_size;
  new_data->face_z_parts = new_data->face_z_elems / kernel_heat_diffusion_3d_part_size;

  int cell_count = new_data->halo_x * new_data->halo_y * new_data->halo_z;
  new_data->main_array = (double*)calloc(cell_count, sizeof(double));
  new_data->next_array = (double*)calloc(cell_count, sizeof(double));

  new_data->neg_x_recv = (double*)calloc(new_data->face_x_elems, sizeof(double));
  new_data->pos_x_send = (double*)calloc(new_data->face_x_elems, sizeof(double));
  new_data->neg_y_recv = (double*)calloc(new_data->face_y_elems, sizeof(double));
  new_data->pos_y_send = (double*)calloc(new_data->face_y_elems, sizeof(double));
  new_data->neg_z_recv = (double*)calloc(new_data->face_z_elems, sizeof(double));
  new_data->pos_z_send = (double*)calloc(new_data->face_z_elems, sizeof(double));
  new_data->pos_x_recv = (double*)calloc(new_data->face_x_elems, sizeof(double));
  new_data->neg_x_send = (double*)calloc(new_data->face_x_elems, sizeof(double));
  new_data->pos_y_recv = (double*)calloc(new_data->face_y_elems, sizeof(double));
  new_data->neg_y_send = (double*)calloc(new_data->face_y_elems, sizeof(double));
  new_data->pos_z_recv = (double*)calloc(new_data->face_z_elems, sizeof(double));
  new_data->neg_z_send = (double*)calloc(new_data->face_z_elems, sizeof(double));

  new_data->pos_x_bins = (std::atomic<int>*)calloc(new_data->face_x_parts, sizeof(std::atomic<int>));
  new_data->neg_x_bins = (std::atomic<int>*)calloc(new_data->face_x_parts, sizeof(std::atomic<int>));
  new_data->pos_y_bins = (std::atomic<int>*)calloc(new_data->face_y_parts, sizeof(std::atomic<int>));
  new_data->neg_y_bins = (std::atomic<int>*)calloc(new_data->face_y_parts, sizeof(std::atomic<int>));
  new_data->pos_z_bins = (std::atomic<int>*)calloc(new_data->face_z_parts, sizeof(std::atomic<int>));
  new_data->neg_z_bins = (std::atomic<int>*)calloc(new_data->face_z_parts, sizeof(std::atomic<int>));

  if(new_data->main_array == NULL || new_data->next_array == NULL ||
     new_data->neg_x_recv == NULL || new_data->pos_x_send == NULL ||
     new_data->neg_y_recv == NULL || new_data->pos_y_send == NULL ||
     new_data->neg_z_recv == NULL || new_data->pos_z_send == NULL ||
     new_data->pos_x_recv == NULL || new_data->neg_x_send == NULL ||
     new_data->pos_y_recv == NULL || new_data->neg_y_send == NULL ||
     new_data->pos_z_recv == NULL || new_data->neg_z_send == NULL ||
     new_data->pos_x_bins == NULL || new_data->neg_x_bins == NULL ||
     new_data->pos_y_bins == NULL || new_data->neg_y_bins == NULL ||
     new_data->pos_z_bins == NULL || new_data->neg_z_bins == NULL)
  {
    kernel_heat_diffusion_3d_free_state(new_data);
    return -1;
  }

  double width = 10.0;
  double height = 10.0;
  double depth = 10.0;
  new_data->dx = width / new_data->halo_x;
  new_data->dx2 = new_data->dx * new_data->dx;
  new_data->dy = height / new_data->halo_y;
  new_data->dy2 = new_data->dy * new_data->dy;
  new_data->dz = depth / new_data->halo_z;
  new_data->dz2 = new_data->dz * new_data->dz;
  new_data->diff = 4.0;
  new_data->dt = (new_data->dx2 * new_data->dy2 * new_data->dz2) /
                 (2 * new_data->diff * (new_data->dy2 * new_data->dz2 + new_data->dx2 * new_data->dz2 + new_data->dx2 * new_data->dy2));

  int cool = 300;
  int hot = 500;
  int radius = 2;
  int radius2 = radius * radius;
  int cx = 2;
  int cy = 2;
  int cz = 2;

  for(int x = 0; x < new_data->halo_x; x++)
  {
    for(int y = 0; y < new_data->halo_y; y++)
    {
      for(int z = 0; z < new_data->halo_z; z++)
      {
        double dx = x * new_data->dx - cx;
        double dy = y * new_data->dy - cy;
        double dz = z * new_data->dz - cz;
        double dist2 = dx * dx + dy * dy + dz * dz;
        int idx = kernel_heat_diffusion_3d_index(new_data, x, y, z);
        new_data->main_array[idx] = (dist2 < radius2) ? hot : cool;
        new_data->next_array[idx] = new_data->main_array[idx];
      }
    }
  }

  void** recv_bufs[6] = {
    (void**)&new_data->neg_x_recv,
    (void**)&new_data->neg_y_recv,
    (void**)&new_data->neg_z_recv,
    (void**)&new_data->pos_x_recv,
    (void**)&new_data->pos_y_recv,
    (void**)&new_data->pos_z_recv
  };
  void** prev_recv_bufs[6] = {
    (void**)&new_data->prev_neg_x_recv,
    (void**)&new_data->prev_neg_y_recv,
    (void**)&new_data->prev_neg_z_recv,
    (void**)&new_data->prev_pos_x_recv,
    (void**)&new_data->prev_pos_y_recv,
    (void**)&new_data->prev_pos_z_recv
  };
  void* send_bufs[6] = {
    (void*)new_data->pos_x_send,
    (void*)new_data->pos_y_send,
    (void*)new_data->pos_z_send,
    (void*)new_data->neg_x_send,
    (void*)new_data->neg_y_send,
    (void*)new_data->neg_z_send
  };
  int recv_ids[6] = {
    new_data->neg_x_id,
    new_data->neg_y_id,
    new_data->neg_z_id,
    new_data->pos_x_id,
    new_data->pos_y_id,
    new_data->pos_z_id
  };
  int send_ids[6] = {
    new_data->pos_x_id,
    new_data->pos_y_id,
    new_data->pos_z_id,
    new_data->neg_x_id,
    new_data->neg_y_id,
    new_data->neg_z_id
  };
  int num_entries[6] = {
    new_data->face_x_parts,
    new_data->face_y_parts,
    new_data->face_z_parts,
    new_data->face_x_parts,
    new_data->face_y_parts,
    new_data->face_z_parts
  };
  int entry_sizes[6] = {
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double),
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double),
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double),
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double),
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double),
    kernel_heat_diffusion_3d_part_size * (int)sizeof(double)
  };

  int err = gran_stencil_init(&new_data->gran_req, recv_bufs, send_bufs, recv_ids, send_ids, num_entries, entry_sizes, 6);
  if(err)
  {
    kernel_heat_diffusion_3d_free_state(new_data);
    return err;
  }
  err = gran_stencil_init(&new_data->prev_gran_req, prev_recv_bufs, send_bufs, recv_ids, send_ids, num_entries, entry_sizes, 6);
  if(err)
  {
    kernel_heat_diffusion_3d_free_state(new_data);
    return err;
  }

  for(int y = 0; y < new_data->halo_y; y++)
  {
    for(int z = 0; z < new_data->halo_z; z++)
    {
      int face_idx = kernel_heat_diffusion_3d_face_x_index(new_data, y, z);
      new_data->prev_neg_x_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, new_data->halo_x - 1, y, z)];
      new_data->prev_pos_x_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, 0, y, z)];
    }
  }
  for(int x = 0; x < new_data->halo_x; x++)
  {
    for(int z = 0; z < new_data->halo_z; z++)
    {
      int face_idx = kernel_heat_diffusion_3d_face_y_index(new_data, x, z);
      new_data->prev_neg_y_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, x, new_data->halo_y - 1, z)];
      new_data->prev_pos_y_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, x, 0, z)];
    }
  }
  for(int x = 0; x < new_data->halo_x; x++)
  {
    for(int y = 0; y < new_data->halo_y; y++)
    {
      int face_idx = kernel_heat_diffusion_3d_face_z_index(new_data, x, y);
      new_data->prev_neg_z_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, x, y, new_data->halo_z - 1)];
      new_data->prev_pos_z_recv[face_idx] = new_data->main_array[kernel_heat_diffusion_3d_index(new_data, x, y, 0)];
    }
  }

  if(DEBUG && id == 0) kernel_heat_diffusion_3d_print_slice(new_data);

  *kernel_data = new_data;
  return 0;
}

typedef struct
{
  kernel_heat_diffusion_3d_data* kernel_data;
} kernel_heat_diffusion_3d_args;

int kernel_heat_diffusion_3d_func(int thread_num, int num_threads, void* args)
{
  kernel_heat_diffusion_3d_args* kernel_args = (kernel_heat_diffusion_3d_args*)args;
  kernel_heat_diffusion_3d_data* kernel_data = kernel_args->kernel_data;

  for(int x = thread_num; x < kernel_data->halo_x; x += num_threads)
  {
    for(int y = 0; y < kernel_data->halo_y; y++)
    {
      for(int z = 0; z < kernel_data->halo_z; z++)
      {
        int idx = kernel_heat_diffusion_3d_index(kernel_data, x, y, z);
        double current = kernel_data->main_array[idx];
        double uxx = 0.0;
        double uyy = 0.0;
        double uzz = 0.0;

        if(x == 0)
        {
          if(kernel_data->neg_x_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_x_index(kernel_data, y, z);
            uxx += kernel_data->prev_neg_x_recv[face_idx] - current;
          }
        }
        else
        {
          uxx += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x - 1, y, z)] - current;
        }

        if(x == kernel_data->halo_x - 1)
        {
          if(kernel_data->pos_x_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_x_index(kernel_data, y, z);
            uxx += kernel_data->prev_pos_x_recv[face_idx] - current;
          }
        }
        else
        {
          uxx += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x + 1, y, z)] - current;
        }

        if(y == 0)
        {
          if(kernel_data->neg_y_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_y_index(kernel_data, x, z);
            uyy += kernel_data->prev_neg_y_recv[face_idx] - current;
          }
        }
        else
        {
          uyy += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x, y - 1, z)] - current;
        }

        if(y == kernel_data->halo_y - 1)
        {
          if(kernel_data->pos_y_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_y_index(kernel_data, x, z);
            uyy += kernel_data->prev_pos_y_recv[face_idx] - current;
          }
        }
        else
        {
          uyy += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x, y + 1, z)] - current;
        }

        if(z == 0)
        {
          if(kernel_data->neg_z_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_z_index(kernel_data, x, y);
            uzz += kernel_data->prev_neg_z_recv[face_idx] - current;
          }
        }
        else
        {
          uzz += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x, y, z - 1)] - current;
        }

        if(z == kernel_data->halo_z - 1)
        {
          if(kernel_data->pos_z_id != -1)
          {
            int face_idx = kernel_heat_diffusion_3d_face_z_index(kernel_data, x, y);
            uzz += kernel_data->prev_pos_z_recv[face_idx] - current;
          }
        }
        else
        {
          uzz += kernel_data->main_array[kernel_heat_diffusion_3d_index(kernel_data, x, y, z + 1)] - current;
        }

        uxx /= kernel_data->dx2;
        uyy /= kernel_data->dy2;
        uzz /= kernel_data->dz2;
        double next = current + kernel_data->dt * kernel_data->diff * (uxx + uyy + uzz);
        kernel_data->next_array[idx] = next;

        if(x == kernel_data->halo_x - 1 && kernel_data->pos_x_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_x_index(kernel_data, y, z);
          kernel_data->pos_x_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->pos_x_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 0, chunk);
          }
        }
        if(y == kernel_data->halo_y - 1 && kernel_data->pos_y_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_y_index(kernel_data, x, z);
          kernel_data->pos_y_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->pos_y_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 1, chunk);
          }
        }
        if(z == kernel_data->halo_z - 1 && kernel_data->pos_z_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_z_index(kernel_data, x, y);
          kernel_data->pos_z_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->pos_z_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 2, chunk);
          }
        }
        if(x == 0 && kernel_data->neg_x_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_x_index(kernel_data, y, z);
          kernel_data->neg_x_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->neg_x_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 3, chunk);
          }
        }
        if(y == 0 && kernel_data->neg_y_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_y_index(kernel_data, x, z);
          kernel_data->neg_y_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->neg_y_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 4, chunk);
          }
        }
        if(z == 0 && kernel_data->neg_z_id != -1)
        {
          int face_idx = kernel_heat_diffusion_3d_face_z_index(kernel_data, x, y);
          kernel_data->neg_z_send[face_idx] = next;
          int chunk = face_idx / kernel_heat_diffusion_3d_part_size;
          int count = ++(kernel_data->neg_z_bins[chunk]);
          if(count == kernel_heat_diffusion_3d_part_size)
          {
            gran_stencil_ready(kernel_data->gran_req, 5, chunk);
          }
        }
      }
    }
  }

  return 0;
}

int kernel_heat_diffusion_3d_run(void* _kernel_data)
{
  kernel_heat_diffusion_3d_data* kernel_data = (kernel_heat_diffusion_3d_data*)_kernel_data;
  kernel_heat_diffusion_3d_args* args = (kernel_heat_diffusion_3d_args*)malloc(sizeof(kernel_heat_diffusion_3d_args));
  if(args == NULL) return -1;

  comm_barrier();
  if(kernel_data->id == 0) printf("Starting 3D heat diffusion computation\n");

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

  for(int iter = 0; iter < kernel_data->iters; iter++)
  {
    err = gran_stencil_start(kernel_data->gran_req);
    if(err) break;

    for(int i = 0; i < kernel_data->face_x_parts; i++)
    {
      kernel_data->pos_x_bins[i] = 0;
      kernel_data->neg_x_bins[i] = 0;
    }
    for(int i = 0; i < kernel_data->face_y_parts; i++)
    {
      kernel_data->pos_y_bins[i] = 0;
      kernel_data->neg_y_bins[i] = 0;
    }
    for(int i = 0; i < kernel_data->face_z_parts; i++)
    {
      kernel_data->pos_z_bins[i] = 0;
      kernel_data->neg_z_bins[i] = 0;
    }

    err = threads_run(t_req, &kernel_heat_diffusion_3d_func, args);
    if(err) break;

    double* swap = kernel_data->next_array;
    kernel_data->next_array = kernel_data->main_array;
    kernel_data->main_array = swap;

    std::chrono::steady_clock::time_point t_comm_start = std::chrono::steady_clock::now();
    err = gran_stencil_end(kernel_data->gran_req);
    if(err) break;

    double* buffer_swap = kernel_data->prev_neg_x_recv;
    kernel_data->prev_neg_x_recv = kernel_data->neg_x_recv;
    kernel_data->neg_x_recv = buffer_swap;

    buffer_swap = kernel_data->prev_pos_x_recv;
    kernel_data->prev_pos_x_recv = kernel_data->pos_x_recv;
    kernel_data->pos_x_recv = buffer_swap;

    buffer_swap = kernel_data->prev_neg_y_recv;
    kernel_data->prev_neg_y_recv = kernel_data->neg_y_recv;
    kernel_data->neg_y_recv = buffer_swap;

    buffer_swap = kernel_data->prev_pos_y_recv;
    kernel_data->prev_pos_y_recv = kernel_data->pos_y_recv;
    kernel_data->pos_y_recv = buffer_swap;

    buffer_swap = kernel_data->prev_neg_z_recv;
    kernel_data->prev_neg_z_recv = kernel_data->neg_z_recv;
    kernel_data->neg_z_recv = buffer_swap;

    buffer_swap = kernel_data->prev_pos_z_recv;
    kernel_data->prev_pos_z_recv = kernel_data->pos_z_recv;
    kernel_data->pos_z_recv = buffer_swap;

    gran_request* gran_swap = kernel_data->prev_gran_req;
    kernel_data->prev_gran_req = kernel_data->gran_req;
    kernel_data->gran_req = gran_swap;

    std::chrono::steady_clock::time_point t_comm_end = std::chrono::steady_clock::now();
    t_comm += std::chrono::duration_cast<std::chrono::duration<double>>(t_comm_end - t_comm_start);
  }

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
    printf("HEAT_DIFFUSION_3D per-node-halo_x: %d per-node-halo_y: %d per-node-halo_z: %d iterations: %d total_time_max: %.5e secs sync_comm_time_max: %.5e secs\n",
           kernel_data->halo_x,
           kernel_data->halo_y,
           kernel_data->halo_z,
           kernel_data->iters,
           max_total_time,
           max_comm_time);
    fflush(stdout);
  }

  return 0;
}

int kernel_heat_diffusion_3d_clean(void* _kernel_data)
{
  kernel_heat_diffusion_3d_free_state((kernel_heat_diffusion_3d_data*)_kernel_data);
  return 0;
}

int kernel_heat_diffusion_3d_load(kernelfuncs* funcs)
{
  funcs->init = &kernel_heat_diffusion_3d_init;
  funcs->parse_args = &kernel_heat_diffusion_3d_parse_args;
  funcs->run = &kernel_heat_diffusion_3d_run;
  funcs->clean = &kernel_heat_diffusion_3d_clean;
  return 0;
}
