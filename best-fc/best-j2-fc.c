#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define PI (3.1415926535897932384626)
#define TWO_PI (2.0*PI)
#define DEG2RAD (PI/180.0)
#define RAD2DEG (180.0/PI)

const double mu = 398600.4415; /* km^3/s^2 */
const double j2 = 1.75553e10;  /* km^5/s^2 */
const double j3 = -2.61913e11; /* km^6/s^2 */

typedef struct { double x, y, z; } vector;

vector add(vector a, vector b)
{
   vector c;
   c.x = a.x + b.x;
   c.y = a.y + b.y;
   c.z = a.z + b.z;
   return c;
}

vector sub(vector a, vector b)
{
   vector c;
   c.x = a.x - b.x;
   c.y = a.y - b.y;
   c.z = a.z - b.z;
   return c;
}

vector mul(double k, vector a)
{
   vector c;
   c.x = k * a.x;
   c.y = k * a.y;
   c.z = k * a.z;
   return c;
}

double dot(vector a, vector b)
{
   return a.x*b.x + a.y*b.y + a.z*b.z;
}

double norm2(vector a)
{
   return dot(a, a);
}

double norm(vector a)
{
   return sqrt(norm2(a));
}

vector cross(vector a, vector b)
{
   vector c;
   c.x = a.y*b.z - b.y*a.z;
   c.y = a.z*b.x - b.z*a.x;
   c.z = a.x*b.y - b.x*a.y;
   return c;
}

vector accel(vector r)
{
   double d, d3, d7, aux1, aux2;
   vector a;
   d = norm(r);
   d3 = pow(d, 3.0);
   d7 = pow(d, 7.0);
   a = mul(-mu/d3, r);
   aux1 = 1.5 * (r.x*r.x + r.y*r.y) - 6.0 * r.z*r.z;
   aux2 = 4.5 * (r.x*r.x + r.y*r.y) - 3.0 * r.z*r.z;
   a.x -= j2 * r.x * aux1 / d7;
   a.y -= j2 * r.y * aux1 / d7;
   a.z -= j2 * r.z * aux2 / d7;
   return a;
}

typedef struct { vector r, v; } vector2;

vector2 rungekutta4(vector2 rv_old, double h)
{
   vector2 rv_new, k1, k2, k3, k4;
   k1.r = rv_old.v;
   k1.v = accel(rv_old.r);
   k2.r = add(rv_old.v, mul(h/2, k1.v));
   k2.v = accel(add(rv_old.r, mul(h/2, k1.r)));
   k3.r = add(rv_old.v, mul(h/2, k2.v));
   k3.v = accel(add(rv_old.r, mul(h/2, k2.r)));
   k4.r = add(rv_old.v, mul(h, k3.v));
   k4.v = accel(add(rv_old.r, mul(h, k3.r)));
   rv_new.r.x = rv_old.r.x + h/6 * (k1.r.x + 2*k2.r.x + 2*k3.r.x + k4.r.x);
   rv_new.r.y = rv_old.r.y + h/6 * (k1.r.y + 2*k2.r.y + 2*k3.r.y + k4.r.y);
   rv_new.r.z = rv_old.r.z + h/6 * (k1.r.z + 2*k2.r.z + 2*k3.r.z + k4.r.z);
   rv_new.v.x = rv_old.v.x + h/6 * (k1.v.x + 2*k2.v.x + 2*k3.v.x + k4.v.x);
   rv_new.v.y = rv_old.v.y + h/6 * (k1.v.y + 2*k2.v.y + 2*k3.v.y + k4.v.y);
   rv_new.v.z = rv_old.v.z + h/6 * (k1.v.z + 2*k2.v.z + 2*k3.v.z + k4.v.z);
   return rv_new;
}

vector2 init_at_equator(double r, double e, double incl)
{
   double v;
   vector2 rv;
   rv.r.x = r;
   rv.r.y = 0.0;
   rv.r.z = 0.0;
   rv.v.x = 0.0;
   v = sqrt((1.0+e)*mu/r);
   rv.v.y = v*cos(incl*DEG2RAD);
   rv.v.z = v*sin(incl*DEG2RAD);
   return rv;
}

double find_best_ecc_and_period(double r, double incl, double *t)
{
   double e0, e1, t2, dt;
   vector ev, h;
   vector2 rv_i, rv_n, rv_f;
   e0 = 0.0;
   do
   {
      rv_i = rv_f = init_at_equator(r, e0, incl);
      dt = 10.0;
      *t = 0.0;
      while (dt > 0.00001)
      {
         while (1)
         {
            rv_n = rungekutta4(rv_f, dt);
            if (rv_f.r.z < 0.0 && rv_n.r.z >= 0.0)
               break;
            rv_f = rv_n;
            *t += dt;
         }
         dt /= 2.0;
      }
      rv_f = rv_i;
      t2 = *t/2;
      dt = 10.0;
      while (t2 >= dt)
      {
         rv_f = rungekutta4(rv_f, dt);
         t2 -= dt;
      }
      rv_f = rungekutta4(rv_f, t2);
      h = cross(rv_f.r, rv_f.v);
      ev = add(mul(-1.0/norm(rv_f.r), rv_f.r), mul(1.0/mu, cross(rv_f.v,h)));
      e1 = norm(ev);
      e0 = (e0+e1)/2;
   }
   while (fabs(e0-e1) > 0.0001*e0);
   return e0;
}

typedef struct { int n; vector2 *rv; double r, e, incl, t, dt, precession; } propagation;

propagation prop_j2(double r, double incl, int n)
{
   propagation p;
   int i;
   p.r = r;
   p.incl = incl;
   p.n = n;
   p.rv = calloc(n+1, sizeof(vector2));
   if (!p.rv)
   {
      fprintf(stderr, "error: out of memory!\n");
      exit(-1);
   }
   p.e = find_best_ecc_and_period(r, incl, &p.t);
   p.dt = p.t/n;
   p.rv[0] = init_at_equator(r, p.e, incl);
   for (i=1; i<=n; i++)
      p.rv[i] = rungekutta4(p.rv[i-1], p.dt);
   p.precession = atan2(p.rv[n].r.y, p.rv[n].r.x);
   return p;
}

vector rot_z(vector v, double ang)
{
   double c, s;
   vector w;
   c = cos(ang);
   s = sin(ang);
   w.x = v.x * c - v.y * s;
   w.y = v.x * s + v.y * c;
   w.z = v.z;
   return w;
}

vector2 find_rv(propagation *p, double t)
{
   int n;
   vector2 rv;
   n = (int)(t / p->dt) % p->n;
   rv = p->rv[n];
   t -= n * p->dt;
   rv = rungekutta4(rv, t);
   n = (int)(t / p->t);
   rv.r = rot_z(rv.r, n * p->precession);
   rv.v = rot_z(rv.v, n * p->precession);
   return rv;
}

double fc_min_dist(propagation *p, int No, int Nso, int Nc)
{
   int Nsat, i, j, k, l;
   double ang, d, dmin, tm_ref;
   vector2 rv_ref, rv_sat;
   Nsat = No * Nso;
   dmin = 1.0 / 0.0;
   for (k=0; k<p->n; k++)
   {
      rv_ref = p->rv[k];
      tm_ref = k * p->dt;
      for (i=0; i<No; i++)
      {
         for (j=0; j<Nso; j++)
         {
            if (!i && !j) continue;
            l = (j*No+(Nsat-i)*Nc) % Nsat;
            rv_sat = find_rv(p, tm_ref + l * p->t/Nsat);
            ang = TWO_PI*i/No - l * p->precession / Nsat; /* + ?? */
            rv_sat.r = rot_z(rv_sat.r, ang);
            d = norm2(sub(rv_ref.r, rv_sat.r));
            if (d < dmin) dmin = d;
         }
      }
   }
   return sqrt(dmin);
}

typedef struct { int Nso, No, Nc; double dmin; } flower_const;

int cmp_fc(const void *v1, const void *v2)
{
   const flower_const *fc1, *fc2;
   fc1 = v1;
   fc2 = v2;
   return (fc1->dmin < fc2->dmin) ? 1 : (fc1->dmin > fc2->dmin) ? -1 : 0;
}

flower_const *find_best_fc(double r, double incl, int Nsat, int *len)
{
   flower_const *fc;
   int cap, No, Nso, Nc;
   double dmin;
   propagation p;
   p = prop_j2(r, incl, 10000);
   cap = 100;
   *len = 0;
   fc = calloc(cap, sizeof(flower_const));
   if (!fc)
   {
      fprintf(stderr, "error: out of memory!\n");
      exit(-1);
   }
   for (No=1; No<=Nsat; No++)
   if (!(Nsat%No))
   for (Nc=0; Nc<No; Nc++)
   {
      Nso = Nsat/No;
      dmin = fc_min_dist(&p, No, Nso, Nc);
      if (*len == cap)
      {
          cap *= 2;
          fc = realloc(fc, cap*sizeof(flower_const));
          if (!fc)
          {
             fprintf(stderr, "error: out of memory!\n");
             exit(-1);
          }
      }
      fc[*len].No = No;
      fc[*len].Nso = Nso;
      fc[*len].Nc = Nc;
      fc[*len].dmin = dmin;
      ++*len;
   }
   qsort(fc, *len, sizeof(flower_const), cmp_fc);
   return fc;
}

int main(int argc, char *argv[])
{
   double r, incl;
   int Nsat, i, len, Nsat_min, Nsat_max, k;
   flower_const *fc;
   time_t ti, tf, t1, t2;
   FILE *f;
   
   if (argc != 7)
   {
      fprintf(stderr, "use: %s Nsat_min Nsat_max r[km] incl[deg] k fname\n", argv[0]);
      fprintf(stderr, "  to find the best k FCs for each Nsat=Nsat_min...Nsat_max\n");
      fprintf(stderr, "  at the given altitud r and inclination incl and save the\n");
      fprintf(stderr, "  results in the fname file (csv format).\n");
      return -1;
   }
   
   Nsat_min = atoi(argv[1]);
   Nsat_max = atoi(argv[2]);
   r = atof(argv[3]);
   incl = atof(argv[4]);
   k = atoi(argv[5]);
   
   if (r < 6500.0)
   {
      fprintf(stderr, "error: r must be >= 6500km\n");
      return -1;
   }
   
   if (incl < 0.0 || incl > 180.0)
   {
      fprintf(stderr, "error: incl must be between 0 and 180 degrees\n");
      return -1;
   }
   
   if (Nsat_min < 1 || Nsat_max > 50000 || Nsat_min > Nsat_max)
   {
      fprintf(stderr, "error: Nsat must be between 1 and 50000\n");
      return -1;
   }
   
   if (k < 1 || k > 20)
   {
      fprintf(stderr, "error: k must be between 1 and 20\n");
      return -1;
   }
 
   f = fopen(argv[6], "w+");
   if (!f)
   {
      fprintf(stderr, "error: cannot open/create %s\n", argv[6]);
      return -1;
   }
 
   time(&t1);
     
   fprintf(f, "Nsat, NumFCs");
   for (i=0; i<k; i++)
      fprintf(f, ", No, Nso, Nc, dmin[km]");
   fprintf(f, ", cputime[s]\n");
     
   for (Nsat=Nsat_min; Nsat<=Nsat_max; Nsat++)
   {  
      time(&ti);
      fc = find_best_fc(r, incl, Nsat, &len);
      time(&tf);
      fprintf(f, "%d, %d", Nsat, len);
      for (i=0; i<k && i<len; i++)
         fprintf(f, ", %d, %d, %d, %f", fc[i].No, fc[i].Nso, fc[i].Nc, fc[i].dmin);
      for (; i<k; i++)
         fprintf(f, ", 0, 0, 0, 0.0");
      fprintf(f, ", %d\n", (int)(tf-ti));
   }
   
   time(&t2);
   
   printf("cputime: %d [sec]\n", (int)(t2-t1));
   
   fclose(f);
     
   return 0;
}
