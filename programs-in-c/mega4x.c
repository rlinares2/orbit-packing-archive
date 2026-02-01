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

double evaluate_fc(int Ni, int No, int Nso, int Nio, int Niso, int Noso, double min_angular_distance)
{
  int i, j, k;
  double incl, raan, m0, ang, min, incl_des;
  min = 2.0 * M_PI;
  incl_des = M_PI / Ni;
  for (i=0; i<Ni; i++)
  {
    for (j=0; j<No; j++)
    {
      for (k=0; k<Nso; k++)
      {
        if (!i && !j && !k) continue;
        incl = 2.0 * M_PI * i / Ni;
        raan = (2.0 * M_PI * j - Nio * incl) / No;
        m0 = (2.0 * M_PI * k - incl * Niso - raan * Noso) / Nso;
        ang = angular_distance(incl_des, 0.0, 0.0, incl + incl_des, raan, m0);
        if (ang < min_angular_distance)
          return ang;
        if (ang < min)
          min = ang;
      }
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

void find_best_fc(double min_angular_distance)
{
  int *list_No, *list_Nso, *list_Nio, *list_Ni, *list_Niso, *list_Noso, cap, len;
  double *list_ang, ang;
  int No, Nso, Ni, Nio, Niso, Noso, i, j;
  len = 0;
  cap = 10;
  list_Ni  = malloc(cap * sizeof(int));
  list_No  = malloc(cap * sizeof(int));
  list_Nso = malloc(cap * sizeof(int));
  list_Nio = malloc(cap * sizeof(int));
  list_Niso = malloc(cap * sizeof(int));
  list_Noso = malloc(cap * sizeof(int));
  list_ang = malloc(cap * sizeof(double));
  for (Ni=1; Ni<=9; Ni+=2)
  for (Nio=0; Nio<Ni; Nio++)
  for (Niso=0; Niso<Ni; Niso++)
    for (No=1; No<40; No++)
    for (Noso=0; Noso<No; Noso++)
      for (Nso=1; Nso<=360; Nso++)
      {
        ang = evaluate_fc(Ni, No, Nso, Nio, Niso, Noso, min_angular_distance);
        if (ang >= min_angular_distance)
        {
          if (len == cap)
          {
            cap *= 2;
            list_No = realloc(list_No, cap * sizeof(int));
            list_Ni = realloc(list_Ni, cap * sizeof(int));
            list_Nso = realloc(list_Nso, cap * sizeof(int));
            list_Nio = realloc(list_Nio, cap * sizeof(int));
            list_Niso = realloc(list_Niso, cap * sizeof(int));
            list_Noso = realloc(list_Noso, cap * sizeof(int));
            list_ang = realloc(list_ang, cap * sizeof(double));
          }
          if (Ni*No*Nso >= 500)
            printf("FC[Ni=%d, No=%d, Nso=%d, Nio=%d, Niso=%d, Noso=%d] --> Nsat=%d, ang_dist=%f\n", Ni, No, Nso, Nio, Niso, Noso, Ni*No*Nso, ang);
          list_No[len]  = No;
          list_Ni[len]  = Ni;
          list_Nso[len] = Nso;
          list_Nio[len]  = Nio;
          list_Niso[len]  = Niso;
          list_Noso[len] = Noso;
          list_ang[len] = ang;
          len++;
        }
      }
  for (i=0; i<10 && i<len; i++)
  {
    for (j=i+1; j<len; j++)
      if (list_Ni[j] * list_No[j] * list_Nso[j] > list_Ni[i] * list_No[i] * list_Nso[i])
      {
        swap(&list_No[j], &list_No[i]);
        swap(&list_Ni[j], &list_Ni[i]);
        swap(&list_Nso[j], &list_Nso[i]);
        swap(&list_Nio[j], &list_Nio[i]);
        swap(&list_Niso[j], &list_Niso[i]);
        swap(&list_Noso[j], &list_Noso[i]);
        swap_f(&list_ang[j], &list_ang[i]);
      }
  }
  printf(" --- BEST 10 CONSTELLATIONS ---\n");
  for (i=0; i<10 && i<len; i++)
  {
    printf("FC[Ni=%d, No=%d, Nso=%d, Nio=%d, Niso=%d, Noso=%d] --> Nsat=%d, ang_dist=%f\n",
      list_Ni[i], list_No[i], list_Nso[i], list_Nio[i], list_Niso[i], list_Noso[i], list_Ni[i]*list_No[i]*list_Nso[i], list_ang[i]);
  }
}

int main(void)
{
  double ang = 1.0 * M_PI/180.0; /* 1 deg */
  setlinebuf(stdout);
  find_best_fc(ang);
  return 0;
}
