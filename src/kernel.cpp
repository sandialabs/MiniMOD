/* MiniMOD  1.0 - A modular communication benchmark 
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS). 
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains 
 * certain rights in this software. */

#include "kernel.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

kernelfuncs * active_kernel;

static int kernel_is_loaded()
{
  return active_kernel != 0;
}

static int kernel_load_result(int err)
{
  if(err)
  {
    free(active_kernel);
    active_kernel = 0;
  }
  return err;
}

int kernel_parse_args_default(void* data,int argc, char** argv)
{
  printf("Not parsing args today!");

  return 0;
}

int kernel_load(char* name, int id, int job_size)
{
  active_kernel = (kernelfuncs*) calloc(1, sizeof(kernelfuncs));
  active_kernel->parse_args = &kernel_parse_args_default;
  active_kernel->id = id;
  active_kernel->job_size = job_size;
  if(id == 0) 
  {
    printf("KERNEL - Searching for ");
    printf("%s\n",name);
  }
  if(strcmp(name,"heat_diffusion_2d") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'heat_diffusion_2d'\n");
    return kernel_load_result(kernel_heat_diffusion_2d_load(active_kernel));
  }

  if(strcmp(name,"heat_diffusion_3d") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'heat_diffusion_3d'\n");
    return kernel_load_result(kernel_heat_diffusion_3d_load(active_kernel));
  }

  if(strcmp(name,"jacobi_residual_2d") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'jacobi_residual_2d'\n");
    return kernel_load_result(kernel_jacobi_residual_2d_load(active_kernel));
  }

  if(strcmp(name,"cmb") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'cmb'\n");
    return kernel_load_result(kernel_cmb_load(active_kernel));
  }

  if(strcmp(name,"collective_bench") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'collective_bench'\n");
    return kernel_load_result(kernel_collective_bench_load(active_kernel));
  }

  if(strcmp(name,"channel_bench") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'channel_bench'\n");
    return kernel_load_result(kernel_channel_bench_load(active_kernel));
  }

  if(strcmp(name,"granularity_bench") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'granularity_bench'\n");
    return kernel_load_result(kernel_granularity_bench_load(active_kernel));
  }

  if(strcmp(name,"partitioned_send_bench") == 0)
  {
    if(id == 0) printf("KERNEL - Loading 'partitioned_send_bench'\n");
    return kernel_load_result(kernel_partitioned_send_bench_load(active_kernel));
  }

#ifdef HAVE_MINIMD
  if(strcmp(name,"minimd") == 0) 
  {
    using namespace Kernel_MiniMD;
    if(id == 0) printf("KERNEL - Loading 'minimd'\n");
    return kernel_load_result(kernel_minimd_load(active_kernel));
  }
#endif

#ifdef HAVE_MINIFE
  if(strcmp(name,"minife") == 0) 
  {

    if(id == 0) printf("KERNEL - Loading 'minife'\n");
    return kernel_load_result(kernel_minife_load(active_kernel));
  }
#endif

  if(id == 0) printf("KERNEL - Not found\n");
  free(active_kernel);
  active_kernel = 0;
  return -2;
}

int kernel_parse_args(int argc, char** argv)
{
  if(!kernel_is_loaded()) return -2;
  return active_kernel->parse_args(&active_kernel->data, argc, argv);
}

int kernel_run()
{
  int err = 0;

  if(!kernel_is_loaded()) return -2;

  err = active_kernel->init(&active_kernel->data, active_kernel->id, active_kernel->job_size);
  if(err) return err;
  err = active_kernel->run(active_kernel->data);
  if(err) return err;
  err = active_kernel->clean(active_kernel->data);

  return err;
}

int kernel_clean()
{
  if(!kernel_is_loaded()) return 0;
  free(active_kernel);
  active_kernel = 0;
  return 0;
}
