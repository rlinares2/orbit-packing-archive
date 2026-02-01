#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NSAT 10000

int No[NSAT+1][91];
int Nso[NSAT+1][91];
int Nc[NSAT+1][91];
double ang_dist[NSAT+1][91];

void read_csv(int n)
{
   char fname[10];
   FILE *f;
   int Nsat, Nsat2;
   fname[0] = (n/10) + '0';
   fname[1] = (n%10) + '0';
   strcpy(&fname[2], ".csv");
   f = fopen(fname, "r");
   while (fgetc(f) != '\n');
   for (Nsat=1; Nsat<=NSAT; Nsat++)
   {
      fscanf(f, " %d, %d, %d, %d, %lf", &Nsat2, &No[Nsat][n],
            &Nso[Nsat][n], &Nc[Nsat][n], &ang_dist[Nsat][n]);
   }
   fclose(f);
}

void write_csv(void)
{
   FILE *f;
   int n, Nsat;
   f = fopen("fc10k.csv", "w+");
   fprintf(f, "Nsat");
   for (n=1; n<=90; n++)
   {
      fprintf(f, ", No@incl=%.2ddeg", n);
      fprintf(f, ", Nso@incl=%.2ddeg", n);
      fprintf(f, ", Nc@incl=%.2ddeg", n);
      fprintf(f, ", ang_dist@incl=%.2ddeg", n);
   }
   fprintf(f, "\n");
   for (Nsat=1; Nsat<=10000; Nsat++)
   {
      fprintf(f, "%d", Nsat);
      for (n=1; n<=90; n++)
      {
         fprintf(f, ", %d", No[Nsat][n]);
         fprintf(f, ", %d", Nso[Nsat][n]);
         fprintf(f, ", %d", Nc[Nsat][n]);
         fprintf(f, ", %f", ang_dist[Nsat][n]);
      }
      fprintf(f, "\n");
   }
   fclose(f);
}

int main(void)
{
   int n;
   for (n=1; n<=90; n++)
      read_csv(n);
   write_csv();
   return 0;
}
