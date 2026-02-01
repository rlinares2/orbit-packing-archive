#define CL_TARGET_OPENCL_VERSION 120

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <CL/cl.h>

#define MAXSAT 16384

#define PI 3.14159265358979323846
#define TWO_PI (2.0*PI)
#define R2D (180.0/PI)
#define D2R (PI/180.0)

const char *source_str =
"__kernel void angular_distance_No_odd(int No, int Nso, float c_incl,     \n"
"       float s_incl, __global float *ang_dist, __global int *best_i,     \n"
"__global int *best_j)                                                    \n"
"{                                                                        \n"
"  int n, i, j, Nc, Nsat, Nsat2, max_i, max_j;                            \n"
"  float raan, m0, c_raan, s_raan, c_m0, s_m0, a, b, c, d, e, max_e;      \n"
"  Nsat  = Nso * No;                                                      \n"
"  Nsat2 = Nso*(No/2+1);                                                  \n"
"  Nc    = get_global_id(0);                                              \n"
"  max_e = -1.0;                                                          \n"
"  for (n=1; n<Nsat2; n++)                                                \n"
"  {                                                                      \n"
"    i = n / Nso;                                                         \n"
"    j = n % Nso;                                                         \n"
"    raan = (6.28318530717958647692*i)/No;                                \n"
"    m0   = (6.28318530717958647692*((No*j-Nc*i) % Nsat))/Nsat;           \n"
"    c_raan = cos(raan);                                                  \n"
"    s_raan = sin(raan);                                                  \n"
"    c_m0   = cos(m0);                                                    \n"
"    s_m0   = sin(m0);                                                    \n"
"    a =  c_raan * c_m0 - s_raan * c_incl * s_m0;                         \n"
"    b = -c_raan * s_m0 - s_raan * c_incl * c_m0;                         \n"
"    c =  c_incl * s_raan * c_m0 + c_incl * c_incl * c_raan * s_m0        \n"
"      +  s_incl * s_incl * s_m0;                                         \n"
"    d = -c_incl * s_raan * s_m0 + c_incl * c_incl * c_raan * c_m0        \n"
"      +  s_incl * s_incl * c_m0;                                         \n"
"    e = 0.5*(a+d+sqrt((a-d)*(a-d)+(b+c)*(b+c)));                         \n"
"    if (e > max_e) { max_e = e; max_i = i; max_j = j; }                  \n"
"  }                                                                      \n"
"  if (max_e > 1.0) max_e = 1.0;                                          \n"
"  ang_dist[Nc] = acos(max_e);                                            \n"
"  best_i[Nc] = max_i;                                                    \n"
"  best_j[Nc] = max_j;                                                    \n"
"}                                                                        \n"
"__kernel void angular_distance_No_even(int No, int Nso, float c_incl,    \n"
"       float s_incl, __global float *ang_dist, __global int *best_i,     \n"
"       __global int *best_j)                                             \n"
"{                                                                        \n"
"  int n, i, j, Nc, Nsat, Nsat2, max_i, max_j, index;                     \n"
"  float raan, m0, c_raan, s_raan, c_m0, s_m0, a, b, c, d, e, max_e;      \n"
"  Nsat  = Nso * No;                                                      \n"
"  Nsat2 = Nso*(No/2+1);                                                  \n"
"  index = get_global_id(0);                                              \n"
"  Nc    = 2*index + 1-(Nso%2);                                           \n"
"  max_e = -1.0;                                                          \n"
"  for (n=1; n<Nsat2; n++)                                                \n"
"  {                                                                      \n"
"    i = n / Nso;                                                         \n"
"    j = n % Nso;                                                         \n"
"    raan = (6.28318530717958647692*i)/No;                                \n"
"    m0   = (6.28318530717958647692*((No*j-Nc*i) % Nsat))/Nsat;           \n"
"    c_raan = cos(raan);                                                  \n"
"    s_raan = sin(raan);                                                  \n"
"    c_m0   = cos(m0);                                                    \n"
"    s_m0   = sin(m0);                                                    \n"
"    a =  c_raan * c_m0 - s_raan * c_incl * s_m0;                         \n"
"    b = -c_raan * s_m0 - s_raan * c_incl * c_m0;                         \n"
"    c =  c_incl * s_raan * c_m0 + c_incl * c_incl * c_raan * s_m0        \n"
"      +  s_incl * s_incl * s_m0;                                         \n"
"    d = -c_incl * s_raan * s_m0 + c_incl * c_incl * c_raan * c_m0        \n"
"      +  s_incl * s_incl * c_m0;                                         \n"
"    e = 0.5*(a+d+sqrt((a-d)*(a-d)+(b+c)*(b+c)));                         \n"
"    if (e > max_e) { max_e = e; max_i = i; max_j = j; }                  \n"
"  }                                                                      \n"
"  if (max_e > 1.0) max_e = 1.0;                                          \n"
"  ang_dist[index] = acos(max_e);                                         \n"
"  best_i[index] = max_i;                                                 \n"
"  best_j[index] = max_j;                                                 \n"
"}                                                                        \n";

cl_device_id init_gpu(const char *gpu_name)
{
   cl_uint i, j, platformCount, deviceCount;
   char* value;
   size_t valueSize;
   cl_platform_id* platforms;
   cl_device_id* devices;

   clGetPlatformIDs(0, NULL, &platformCount);
   platforms = (cl_platform_id*) malloc(sizeof(cl_platform_id) * platformCount);
   clGetPlatformIDs(platformCount, platforms, NULL);

   for (i = 0; i < platformCount; i++)
   {
      clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU, 0, NULL, &deviceCount);
      devices = (cl_device_id*) malloc(sizeof(cl_device_id) * deviceCount);
      clGetDeviceIDs(platforms[i], CL_DEVICE_TYPE_GPU, deviceCount, devices, NULL);
      for (j = 0; j < deviceCount; j++)
      {
         clGetDeviceInfo(devices[j], CL_DEVICE_NAME, 0, NULL, &valueSize);
         value = (char*) malloc(valueSize);
         clGetDeviceInfo(devices[j], CL_DEVICE_NAME, valueSize, value, NULL);
         if (!strcmp(value, gpu_name))
            return devices[j];
         free(value);
      }
      free(devices);
    }
    free(platforms);
    fprintf(stderr, "error: gpu device %s not found!\n", gpu_name);
    exit(EXIT_FAILURE);
    return 0;
}

int main(int argc, char *argv[])
{
  cl_int Nsat_min, Nsat_max, Nsat, No, Nso, Nc;
  cl_int *best_i, *best_j, *best_No, *best_Nso, *best_Nc;
  cl_float *ang_dist, incl, cos_incl, sin_incl, *min_ang_dist;
  size_t global_item_size, local_item_size, source_size;
  time_t t1, t2;
  int k, l;
  FILE *f;
  cl_device_id device_id;
  cl_context context;
  cl_command_queue command_queue;
  cl_program program;
  cl_kernel kernel_even, kernel_odd;
  cl_mem ang_dist_mem_obj, best_i_mem_obj, best_j_mem_obj;
  
  if (argc != 7)
  {
     printf("use: %s Nsat_min Nsat_max incl[deg] k fname gpu\n", argv[0]);
     printf("  fname: output csv file for best k FCs for each number of satellites\n");
     printf("  gpu: name of gpu device\n");
     return EXIT_FAILURE;
  }
  
  Nsat_min = atoi(argv[1]);
  Nsat_max = atoi(argv[2]);
  if (Nsat_min < 1 || Nsat_max < Nsat_min || Nsat_max >= MAXSAT)
  {
     fprintf(stderr, "error: invalid parameters\n");
     return EXIT_FAILURE;
  }
  
  incl = atof(argv[3]) * D2R;
  cos_incl = cos(incl);
  sin_incl = sin(incl);

  ang_dist = malloc(MAXSAT * sizeof(cl_float));
  best_i = malloc(MAXSAT * sizeof(cl_int));
  best_j = malloc(MAXSAT * sizeof(cl_int));

  k = atoi(argv[4]);
  if (k < 1 || k >= 20)
  {
     fprintf(stderr, "error: k must be between 1 and 20\n");
     return EXIT_FAILURE;
  }
  
  best_No  = calloc(k, sizeof(cl_int));
  best_Nso = calloc(k, sizeof(cl_int));
  best_Nc  = calloc(k, sizeof(cl_int));
  min_ang_dist = calloc(k, sizeof(cl_float));

  f = fopen(argv[5], "w+");
  if (!f)
  {
     fprintf(stderr, "error: cannot open/create %s\n", argv[4]);
     return EXIT_FAILURE;
  }
  fprintf(f, "Nsat, ");
  for (l=0; l<k-1; l++)
     fprintf(f, "No, Nso, Nc, ang_dist [deg], ");
  fprintf(f, "No, Nso, Nc, ang_dist [deg]\n");
  
  device_id = init_gpu(argv[6]);
  context = clCreateContext(NULL, 1, &device_id, NULL, NULL, NULL);
  command_queue = clCreateCommandQueue(context, device_id, 0, NULL);
  
  source_size = strlen(source_str);
  program = clCreateProgramWithSource(context, 1, (const char **)&source_str,
    (const size_t *)&source_size, NULL);

  clBuildProgram(program, 1, &device_id, NULL, NULL, NULL);

  kernel_even = clCreateKernel(program, "angular_distance_No_even", NULL);
  kernel_odd  = clCreateKernel(program, "angular_distance_No_odd",  NULL);

  ang_dist_mem_obj = clCreateBuffer(context, CL_MEM_WRITE_ONLY,
                                   MAXSAT*sizeof(cl_float), NULL, NULL);
  best_i_mem_obj = clCreateBuffer(context, CL_MEM_WRITE_ONLY,
                                   MAXSAT*sizeof(cl_int), NULL, NULL);
  best_j_mem_obj = clCreateBuffer(context, CL_MEM_WRITE_ONLY,
                                   MAXSAT*sizeof(cl_int), NULL, NULL);

  time(&t1);
  
  clSetKernelArg(kernel_even, 2, sizeof(cl_float), (void *)&cos_incl);
  clSetKernelArg(kernel_even, 3, sizeof(cl_float), (void *)&sin_incl);
  clSetKernelArg(kernel_even, 4, sizeof(cl_mem), (void *)&ang_dist_mem_obj);
  clSetKernelArg(kernel_even, 5, sizeof(cl_mem), (void *)&best_i_mem_obj);
  clSetKernelArg(kernel_even, 6, sizeof(cl_mem), (void *)&best_j_mem_obj);

  clSetKernelArg(kernel_odd, 2, sizeof(cl_float), (void *)&cos_incl);
  clSetKernelArg(kernel_odd, 3, sizeof(cl_float), (void *)&sin_incl);
  clSetKernelArg(kernel_odd, 4, sizeof(cl_mem), (void *)&ang_dist_mem_obj);
  clSetKernelArg(kernel_odd, 5, sizeof(cl_mem), (void *)&best_i_mem_obj);
  clSetKernelArg(kernel_odd, 6, sizeof(cl_mem), (void *)&best_j_mem_obj);
  
  for (Nsat=Nsat_min; Nsat<=Nsat_max; Nsat++)
  {
    if (Nsat == 1)
    {
       fprintf(f, "1, 1, 1, 0, 360.000000");
       for (l=1; l<k; l++)
	  fprintf(f, ", 0, 0, 0, 0.0");
       fprintf(f, "\n");
       continue;
    }
    memset(min_ang_dist, 0, k*sizeof(cl_float));
    for (No=1; No<=Nsat; No++)
    if (Nsat % No == 0)
    {
      Nso = Nsat/No;
      if (No%2)
      {
         clSetKernelArg(kernel_odd, 0, sizeof(cl_int), (void *)&No);
         clSetKernelArg(kernel_odd, 1, sizeof(cl_int), (void *)&Nso);

         local_item_size = 32;
         global_item_size = ((No+31)/32)*32;
         clEnqueueNDRangeKernel(command_queue, kernel_odd, 1, NULL,
            &global_item_size, &local_item_size, 0, NULL, NULL);

         clEnqueueReadBuffer(command_queue, ang_dist_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_float), ang_dist, 0, NULL, NULL);
         clEnqueueReadBuffer(command_queue, best_i_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_int), best_i, 0, NULL, NULL);
         clEnqueueReadBuffer(command_queue, best_j_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_int), best_j, 0, NULL, NULL);

         for (Nc=0; Nc<No; Nc++)
         {
            if (min_ang_dist[k-1] <= ang_dist[Nc])
            {
                for (l=k-1; l && min_ang_dist[l-1] <= ang_dist[Nc]; l--);
                memmove(&min_ang_dist[l+1], &min_ang_dist[l],
                   (k-1-l)*sizeof(cl_float));
                min_ang_dist[l] = ang_dist[Nc];
                best_No[l]      = No;
                best_Nso[l]     = Nso;
                best_Nc[l]      = Nc;
            }
         }
       }
       else
       {
         clSetKernelArg(kernel_even, 0, sizeof(cl_int), (void *)&No);
         clSetKernelArg(kernel_even, 1, sizeof(cl_int), (void *)&Nso);

         local_item_size = 32;
         global_item_size = (((No+1)/2+31)/32)*32;
         clEnqueueNDRangeKernel(command_queue, kernel_even, 1, NULL,
            &global_item_size, &local_item_size, 0, NULL, NULL);

         clEnqueueReadBuffer(command_queue, ang_dist_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_float), ang_dist, 0, NULL, NULL);
         clEnqueueReadBuffer(command_queue, best_i_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_int), best_i, 0, NULL, NULL);
         clEnqueueReadBuffer(command_queue, best_j_mem_obj, CL_TRUE, 0,
                             No*sizeof(cl_int), best_j, 0, NULL, NULL);

         for (Nc=0; Nc<(No+1)/2; Nc++)
         {
            if (min_ang_dist[k-1] <= ang_dist[Nc])
            {
                for (l=k-1; l && min_ang_dist[l-1] <= ang_dist[Nc]; l--);
                memmove(&min_ang_dist[l+1], &min_ang_dist[l],
                   (k-1-l)*sizeof(cl_float));
                min_ang_dist[l] = ang_dist[Nc];
                best_No[l]      = No;
                best_Nso[l]     = Nso;
                best_Nc[l]      = 2*Nc + 1 - (Nso%2);
            }
         }       
       }
    }
    for (l=0; l<k; l++)
       if (!best_No[l])
	  min_ang_dist[l] = 0.0;
    fprintf(f, "%d, ", (int)Nsat);
    for (l=0; l<k-1; l++)
       fprintf(f, "%d, %d, %d, %f, ", (int)best_No[l], (int)best_Nso[l],
          (int)best_Nc[l], (double)min_ang_dist[l]*R2D);
    fprintf(f, "%d, %d, %d, %f\n", (int)best_No[l], (int)best_Nso[l],
       (int)best_Nc[l], (double)min_ang_dist[l]*R2D);
  }
  
  time(&t2);
  printf("time: %d [sec]\n", (int)(t2-t1));

  clFlush(command_queue);
  clFinish(command_queue);
  clReleaseKernel(kernel_even);
  clReleaseKernel(kernel_odd);
  clReleaseProgram(program);
  clReleaseMemObject(ang_dist_mem_obj);
  clReleaseCommandQueue(command_queue);
  clReleaseContext(context);

  free(ang_dist);
  fclose(f);
  return EXIT_SUCCESS;
}
