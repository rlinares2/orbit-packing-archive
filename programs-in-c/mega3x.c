#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* computes the minimum angular distance between two satellites moving in circular orbits (same radius) */
double angular_distance(double incl_1, double raan_1, double m0_1, double incl_2, double raan_2, double m0_2)
{
  double delta_raan, delta_m0, cos_delta_raan, sin_delta_raan, cos_delta_m0, sin_delta_m0, cos_incl_1, sin_incl_1, cos_incl_2, sin_incl_2, a, b, c, d, aux1;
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
  a =  cos_delta_raan * cos_delta_m0 - sin_delta_raan * cos_incl_2 * sin_delta_m0;
  b = -cos_delta_raan * sin_delta_m0 - sin_delta_raan * cos_incl_2 * cos_delta_m0;
  c =  cos_incl_1 * sin_delta_raan * cos_delta_m0 + cos_incl_1 * cos_incl_2 * cos_delta_raan * sin_delta_m0 + sin_incl_1 * sin_incl_2 * sin_delta_m0;
  d = -cos_incl_1 * sin_delta_raan * sin_delta_m0 + cos_incl_1 * cos_incl_2 * cos_delta_raan * cos_delta_m0 + sin_incl_1 * sin_incl_2 * cos_delta_m0;
  aux1 = 0.5*(a+d+sqrt((a-d)*(a-d)+(b+c)*(b+c)));
  return acos(aux1);
}

double evaluate_fc(int No, int Nso, int Nc, double incl, double min_angular_distance)
{
  int i, j;
  double raan, m0, ang, min;
  min = 2.0 * M_PI;
  for (i=0; i<No; i++)
  {
    for (j=0; j<Nso; j++)
    {
      if (!i && !j) continue;
      raan = 2.0 * M_PI * i / No;
      m0 = (2.0 * M_PI * j - raan * Nc) / Nso;
      ang = angular_distance(incl, 0.0, 0.0, incl, raan, m0);
      if (ang < min_angular_distance)
        return ang;
      if (ang < min)
        min = ang;
    }
  }
  return min;
}

void swap(int *x, int *y)
{
  int tmp;
  tmp = *x;
  *x = *y;
  *y = tmp;
}

void swap_f(double *x, double *y)
{
  double tmp;
  tmp = *x;
  *x = *y;
  *y = tmp;
}

void find_best_fc(double incl, double min_angular_distance)
{
  int *list_No, *list_Nso, *list_Nc, cap, len;
  double *list_ang, ang;
  int No, Nso, Nc, i, j;
  len = 0;
  cap = 10;
  list_No  = malloc(cap * sizeof(int));
  list_Nc  = malloc(cap * sizeof(int));
  list_Nso = malloc(cap * sizeof(int));
  list_ang = malloc(cap * sizeof(double));
  for (No=1; No<=360; No++)
    for (Nc=0; Nc<No; Nc++)
      for (Nso=1; Nso<=360; Nso++)
      {
        ang = evaluate_fc(No, Nso, Nc, incl, min_angular_distance);
        if (ang >= min_angular_distance)
        {
          if (len == cap)
          {
            cap *= 2;
            list_No = realloc(list_No, cap * sizeof(int));
            list_Nc = realloc(list_Nc, cap * sizeof(int));
            list_Nso = realloc(list_Nso, cap * sizeof(int));
            list_ang = realloc(list_ang, cap * sizeof(double));
          }
          list_No[len]  = No;
          list_Nc[len]  = Nc;
          list_Nso[len] = Nso;
          list_ang[len] = ang;
          len++;
        }
      }
  for (i=0; i<10 && i<len; i++)
  {
    for (j=i+1; j<len; j++)
      if (list_No[j] * list_Nso[j] > list_No[i] * list_Nso[i])
      {
        swap(&list_No[j], &list_No[i]);
        swap(&list_Nc[j], &list_Nc[i]);
        swap(&list_Nso[j], &list_Nso[i]);
        swap_f(&list_ang[j], &list_ang[i]);
      }
  }
  for (i=0; i<10 && i<len; i++)
  {
    printf("FC[No=%d, Nso=%d, Nc=%d] --> Nsat = %d, ang_dist = %f\n",
      list_No[i], list_Nso[i], list_Nc[i], list_No[i] * list_Nso[i], list_ang[i]);
  }
}

int main(void)
{
  double ang = 1.0 * M_PI/180.0; /* 1 deg */
  double incl = 90.0 * M_PI/180.0; /* 30 deg */
  setlinebuf(stdout);
  find_best_fc(incl, ang);
  return 0;
}
