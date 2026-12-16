/* MiniMOD  1.0 - A modular communication benchmark 
 * Copyright (2025) National Technology  Engineering Solutions of Sandia, LLC (NTESS). 
 * Under the terms of Contract DE-NA0003525 with NTESS, the U.S. Government retains 
 * certain rights in this software. */

#include<stdio.h>
#include "kernel.h"
#include "comm.h"
#include "gran.h"
#include "threads.h"
#include <stdlib.h>

void help()
{
  printf("Run as ./minimod <kernel_module> <comm_module> <gran_module> <thread_module> [kernel_args...]\n");
  printf("kernel_args are kernel-module specific and may be required or optional.\n");
  exit(EXIT_FAILURE);
}


void print_err(const char* message, int err)
{
  printf("%s\n",message);
  if(err == -1)
  {
    printf("Funtionality Under Development\n");
  }
  else if (err == -2)
  {
    printf("Module not found\n");
  }
  else if (err == -9)
  {
    printf("Loaded comm module doesn't support threads\n");
  }
}



int main(int argc, char** argv)
{
  if(argc < 5)
  {
    help();
  }
  
  int err = 0;
  int my_id = -1;
  int job_size = -1;
  int threads_loaded = 0;
  int gran_loaded = 0;
  int comm_loaded = 0;
  int comm_initialized = 0;
  int kernel_loaded = 0;

  err = threads_load(argv[4]);
  if(err) {
    print_err("Error in thread_load\n", err);
    goto cleanup;
  }
  threads_loaded = 1;

  err = gran_load(argv[3]);
  if(err) {
    print_err("Error in gran_load\n", err);
    goto cleanup;
  }
  gran_loaded = 1;

  err = comm_load(argv[2]);
  if(err) {
    print_err("Error in comm_load\n", err);
    goto cleanup;
  }
  comm_loaded = 1;

  err = gran_init();
  if(err) {
    print_err("Error in gran_init\n", err);
    goto cleanup;
  }

  err = comm_init(gran_thread_req());
  if(err) {
    print_err("Error in comm_init\n", err);
    goto cleanup;
  }
  comm_initialized = 1;

  err = comm_get_id(&my_id);
  if(err) {
    print_err("Error in comm_get_id\n", err);
    goto cleanup;
  }

  err = comm_get_job_size(&job_size);
  if(err) {
    print_err("Error in comm_get_job_size\n", err);
    goto cleanup;
  }


  if(my_id == 0) 
  {
    printf("-- Starting MiniMOD --\n");
    printf("Run Command: ");
    for(int i = 0; i < argc; ++i) printf("%s ",argv[i]);
    printf("\n");
  }

  err = kernel_load(argv[1], my_id, job_size);
  if(err) {
    print_err("Error in kernel_load\n", err);
    goto cleanup;
  }
  kernel_loaded = 1;

  err = kernel_parse_args(argc - 5, argv + 5);
  if(err) {
    print_err("Error in kernel_parse_args\n", err);
    goto cleanup;
  }

  if(my_id == 0) printf("KERNEL Start\n");
  err = kernel_run();
  if(err) {
    print_err("Error found in running kernel\n",err);
    goto cleanup;
  }

cleanup:
  if(kernel_loaded)
  {
    int cleanup_err = kernel_clean();
    if(cleanup_err && err == 0)
    {
      print_err("Error found in cleaning kernel\n", cleanup_err);
      err = cleanup_err;
    }
    if(my_id == 0 && err == 0) printf("KERNEL Finish\n");
  }

  if(gran_loaded)
  {
    int cleanup_err = gran_clean();
    if(cleanup_err && err == 0)
    {
      print_err("Error found in cleaning granularity\n", cleanup_err);
      err = cleanup_err;
    }
  }

  if(comm_loaded)
  {
    int cleanup_err = comm_initialized ? comm_clean() : comm_unload();
    if(cleanup_err && err == 0)
    {
      print_err("Error found in cleaning comm\n", cleanup_err);
      err = cleanup_err;
    }
  }

  if(threads_loaded)
  {
    int cleanup_err = threads_unload();
    if(cleanup_err && err == 0)
    {
      print_err("Error found in unloading threads\n", cleanup_err);
      err = cleanup_err;
    }
  }

  return err;
}
