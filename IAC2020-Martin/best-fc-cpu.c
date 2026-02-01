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
  int No, Nso, Nc;
};

double evaluate_fc(struct fc *fc, double incl)
{
  int i, j, Nsat;
  double raan, m0, ang, ang_dist;
  ang_dist = TWO_PI;
  Nsat = fc->No * fc->Nso;
  for (i=0; i<=fc->No/2; i++)
  {
    for (j=0; j<fc->Nso; j++)
    {
      if (!i && !j) continue;
      raan = TWO_PI * i / fc->No;
      m0 = (TWO_PI * ((j * fc->No - i * fc->Nc) % Nsat)) / Nsat;
      ang = angular_distance(incl, 0.0, 0.0, incl, raan, m0);
      if (ang < ang_dist)
        ang_dist = ang;
    }
  }
  return ang_dist;
}

void find_best_fc(FILE *f, int Nsat_min, int Nsat_max, double incl)
{
  struct fc best_fc, fc;
  double best_ang, ang;
  int Nsat;
  fprintf(f, "Nsat, No, Nso, Nc, ang_dist [deg]\n");
  for (Nsat=Nsat_min; Nsat<=Nsat_max; Nsat++)
  {
     best_ang = 0.0;
     for (fc.No=1; fc.No<=Nsat; fc.No++)
     if (Nsat % fc.No == 0)
     {
       fc.Nso = Nsat/fc.No;
       if (fc.No%2)
       for (fc.Nc=0; fc.Nc<fc.No; fc.Nc++)
       {
         ang = evaluate_fc(&fc, incl);
         if (ang > best_ang)
         {
            best_ang = ang;
            best_fc = fc;
         }
       }
       else
       for (fc.Nc=1-fc.Nso%2; fc.Nc<fc.No; fc.Nc+=2)
       {
         ang = evaluate_fc(&fc, incl);
         if (ang > best_ang)
         {
            best_ang = ang;
            best_fc = fc;
         }
       }
     }
     fprintf(f, "%d, %d, %d, %d, %f\n", Nsat, best_fc.No, best_fc.Nso,
             best_fc.Nc, best_ang * R2D);
  }
}

int main(int argc, char *argv[])
{
  int Nsat_min, Nsat_max;
  double incl;
  time_t t1, t2;
  FILE *f;
  
  if (argc != 5)
  {
     printf("use: %s Nsat_min Nsat_max incl[deg] fname\n", argv[0]);
     printf("  fname: output csv file for best FC for each number of satellites\n");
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
  f = fopen(argv[4], "w+");
  if (!f)
  {
     fprintf(stderr, "error: cannot open/create %s\n", argv[4]);
     return EXIT_FAILURE;
  }

  time(&t1);
  find_best_fc(f, Nsat_min, Nsat_max, incl);
  time(&t2);
  printf("time: %d [sec]\n", (int)(t2-t1));

  fclose(f);
  return EXIT_SUCCESS;
}
