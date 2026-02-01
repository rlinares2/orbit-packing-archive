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

void evaluate_fc(int No, int Nso, int Nc, double incl, double min_angular_distance)
{
  int i, j, fail;
  double raan, m0;
  fail = 0;
  for (i=0; i<No && !fail; i++)
  {
    for (j=0; j<Nso && !fail; j++)
    {
      if (!i && !j) continue;
      raan = 2.0 * M_PI * i / No;
      m0 = (2.0 * M_PI * j - raan * Nc) / Nso;
      if (angular_distance(incl, 0.0, 0.0, incl, raan, m0) < min_angular_distance)
        fail = 1;
    }
  }
  //printf("FC[No=%d, Nso=%d Nc=%d]: %s\n", No, Nso, Nc, (fail) ? "failed" : "ok");
  if (!fail && No*Nso >= 1200) printf("FC[No = %d, Nso = %d, Nc = %d] --> Nsat = %d\n", No, Nso, Nc, No*Nso);
}

int main(void)
{
  int No, Nso, Nc;
  double ang = 1.0 * M_PI/180.0; /* 1 deg */
  double incl = 45.0 * M_PI/180.0; /* 30 deg */
  setlinebuf(stdout);
  for (No=1; No<=360; No++)
    for (Nc=0; Nc<No; Nc++)
      for (Nso=1; Nso<=360; Nso++)
        evaluate_fc(No, Nso, Nc, incl, ang);
  printf("minimum distance in space = %f [km]\n", 2.0 * sin(ang/2.0) * 7000.0);
  return 0;
}
