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

void create_random_constellation(int trials_per_satellite, double min_angular_distance)
{
  int array_len, array_cap;
  double *incl, *raan, *m0;
  array_len = 0;
  array_cap = 10;
  incl = malloc(array_cap * sizeof(double));
  raan = malloc(array_cap * sizeof(double));
  m0   = malloc(array_cap * sizeof(double));
  while (1)
  {
    int i, j, found;
    if (array_len == array_cap)
    {
      array_cap *= 2;
      incl = realloc(incl, array_cap * sizeof(double));
      raan = realloc(raan, array_cap * sizeof(double));
      m0   = realloc(m0,   array_cap * sizeof(double));
    }
    found = 0;
    for (i=0; i<trials_per_satellite && !found; i++)
    {
      incl[array_len] = M_PI * drand48(); /* 45.0 * M_PI/180.0; */ /* not random */
      raan[array_len] = 2.0 * M_PI * drand48();
      m0  [array_len] = 2.0 * M_PI * drand48();
      found = 1;
      for (j=0; j<array_len && found; j++)
        if (angular_distance(incl[j], raan[j], m0[j], incl[array_len], raan[array_len], m0[array_len]) < min_angular_distance)
          found = 0;
    }
    if (!found) break;
    printf("orbit #%d: incl = %f, raan = %f, m0 = %f [trials = %d]\n", array_len+1, incl[array_len], raan[array_len], m0[array_len], i+1);
    array_len++;
  }
}

int main(void)
{
  double ang = 1.0 * M_PI/180.0; /* 1 deg */
  setlinebuf(stdout);
  create_random_constellation(50000000, ang);
  printf("maximum number of points = %d\n", (int)(2.0/(1.0-cos(ang/2.0))));
  printf("minimum distance in space = %f [km]\n", 2.0 * sin(ang/2.0) * 7000.0);
  return 0;
}
