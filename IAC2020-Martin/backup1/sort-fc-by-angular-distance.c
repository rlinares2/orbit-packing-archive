#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#define PI 3.14159265358979323846
#define TWO_PI (2.0*PI)
#define R2D (180.0/PI)
#define D2R (PI/180.0)

/**************************************************************************/
/* computes the minimum angular distance between two satellites moving in */
/* circular orbits (same radius)                                          */
/**************************************************************************/
double angular_distance(double incl_1, double raan_1, double m0_1,
                        double incl_2, double raan_2, double m0_2)
{
  double delta_raan, delta_m0, cos_delta_raan, sin_delta_raan, cos_delta_m0;
  double sin_delta_m0, cos_incl_1, sin_incl_1, cos_incl_2, sin_incl_2, a, b;
  double c, d, aux1;
  delta_raan     = raan_2 - raan_1;
  delta_m0       = m0_2   - m0_1;
  cos_delta_raan = cos(delta_raan);
  sin_delta_raan = sin(delta_raan);
  cos_delta_m0   = cos(delta_m0);
  sin_delta_m0   = sin(delta_m0);
  cos_incl_1     = cos(incl_1);
  sin_incl_1     = sin(incl_1);
  cos_incl_2     = cos(incl_2);
  sin_incl_2     = sin(incl_2);
  a =  cos_delta_raan*cos_delta_m0 - sin_delta_raan*cos_incl_2*sin_delta_m0;
  b = -cos_delta_raan*sin_delta_m0 - sin_delta_raan*cos_incl_2*cos_delta_m0;
  c =  cos_incl_1*sin_delta_raan*cos_delta_m0
    +  cos_incl_1*cos_incl_2*cos_delta_raan*sin_delta_m0
    +  sin_incl_1*sin_incl_2*sin_delta_m0;
  d = -cos_incl_1*sin_delta_raan*sin_delta_m0
    +  cos_incl_1*cos_incl_2*cos_delta_raan*cos_delta_m0
    +  sin_incl_1*sin_incl_2*cos_delta_m0;
  aux1 = 0.5*(a+d+sqrt((a-d)*(a-d)+(b+c)*(b+c)));
  return acos(aux1);
}

struct fc
{
  int No, Nso, Nc, Nsat;
  double ang_dist;
};

double evaluate_fc(struct fc *fc, double incl)
{
  int i, j;
  double raan, m0, ang;
  fc->ang_dist = TWO_PI;
  for (i=0; i<fc->No; i++)
  {
    for (j=0; j<fc->Nso; j++)
    {
      if (!i && !j) continue;
      raan = TWO_PI * i / fc->No;
      m0 = (TWO_PI * ((j * fc->No - i * fc->Nc) % fc->Nsat)) / fc->Nsat;
      ang = angular_distance(incl, 0.0, 0.0, incl, raan, m0);
      if (ang < fc->ang_dist)
        fc->ang_dist = ang;
    }
  }
  return fc->ang_dist;
}

int comp_fc(struct fc *fc1, struct fc *fc2)
{
  return fc2->ang_dist > fc1->ang_dist;
}

void sort_fc_by_angular_distance(FILE *f1, FILE *f2, int Nsat_min,
                                 int Nsat_max, double incl)
{
  struct fc *list_fc, fc;
  int i, cap, len, Nsat;
  len = 0;
  cap = 10;
  list_fc  = malloc(cap * sizeof(struct fc));
  fprintf(f1, "No, Nso, Nc, incl [deg], Nsat, min_ang_dist [deg]\n");
  for (Nsat=Nsat_min; Nsat<=Nsat_max; Nsat++)
  for (fc.No=1; fc.No<=Nsat; fc.No++)
  if (Nsat % fc.No == 0)
  {
    fc.Nso = Nsat/fc.No;
    fc.Nsat = fc.No * fc.Nso;
    for (fc.Nc=0; fc.Nc<fc.No; fc.Nc++)
    {
      evaluate_fc(&fc, incl);
      if (len == cap)
      {
        cap *= 2;
        list_fc = realloc(list_fc, cap * sizeof(struct fc));
      }
      fprintf(f1, "%d, %d, %d, %f, %d, %f\n", fc.No, fc.Nso, fc.Nc,
             incl*R2D, Nsat, fc.ang_dist*R2D);
      list_fc[len++]  = fc;
    }
  }
  qsort(list_fc, len, sizeof(struct fc),
        (int (*)(const void*, const void*))comp_fc);
  fprintf(f2, "No, Nso, Nc, incl [deg], Nsat, min_ang_dist [deg]\n");
  for (i=0; i<len; i++)
  {
     fprintf(f2, "%d, %d, %d, %f, %d, %f\n", list_fc[i].No, list_fc[i].Nso,
        list_fc[i].Nc, incl*R2D, list_fc[i].Nsat, list_fc[i].ang_dist*R2D);
  }
}

int main(int argc, char *argv[])
{
  int Nsat_min, Nsat_max;
  double incl;
  time_t t1, t2;
  FILE *f1, *f2;
  
  if (argc != 6)
  {
     printf("use: %s Nsat_min Nsat_max incl[deg] fname1 fname2\n", argv[0]);
     printf("  fname1: output csv file for FC list\n");
     printf("  fname2: output csv file for sorted list\n");
     return EXIT_FAILURE;
  }
  Nsat_min = atoi(argv[1]);
  Nsat_max = atoi(argv[2]);
  incl = atof(argv[3]) * D2R;
  if (Nsat_min < 1 || Nsat_max < Nsat_min)
  {
     fprintf(stderr, "error: invalid parameters\n");
     return EXIT_FAILURE;
  }
  f1 = fopen(argv[4], "w+");
  if (!f1)
  {
     fprintf(stderr, "error: cannot open/create %s\n", argv[4]);
     return EXIT_FAILURE;
  }
  f2 = fopen(argv[5], "w+");
  if (!f2)
  {
     fprintf(stderr, "error: cannot open/create %s\n", argv[5]);
     return EXIT_FAILURE;
  }
  time(&t1);
  sort_fc_by_angular_distance(f1, f2, Nsat_min, Nsat_max, incl);
  time(&t2);
  printf("time: %d [sec]\n", (int)(t2-t1));
  fclose(f1);
  fclose(f2);
  return EXIT_SUCCESS;
}
