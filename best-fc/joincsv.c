#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NSAT 2000

int No[NSAT+1][10][181];
int Nso[NSAT+1][10][181];
int Nc[NSAT+1][10][181];
double ang_dist[NSAT+1][10][181];

void read_csv(int n)
{
   char fname[10];
   FILE *f;
   int Nsat, Nsat2, l;
   if (n <= 90)
   {
      fname[0] = (n/10) + '0';
      fname[1] = (n%10) + '0';
      strcpy(&fname[2], ".csv");
   }
   else
   {
      fname[0] = (n/100) + '0';
      fname[1] = ((n/10)%10) + '0';
      fname[2] = (n%10) + '0';
      strcpy(&fname[3], ".csv");
   }
   f = fopen(fname, "r");
   while (fgetc(f) != '\n');
   for (Nsat=1; Nsat<=NSAT; Nsat++)
   {
      fscanf(f, " %d", &Nsat2);
      for (l=0; l<10; l++)
         fscanf(f, ", %d, %d, %d, %lf", &No[Nsat][l][n],
            &Nso[Nsat][l][n], &Nc[Nsat][l][n], &ang_dist[Nsat][l][n]);
   }
   fclose(f);
}

void write_csv(void)
{
   FILE *f;
   int n, l, Nsat;
   f = fopen("fc2k.csv", "w+");
   fprintf(f, "Nsat");
   for (n=1; n<=180; n++)
   {
      for (l=0; l<10; l++)
      {
         fprintf(f, ", FC[%.2d].No@incl=%.2ddeg", l+1, n);
         fprintf(f, ", FC[%.2d].Nso@incl=%.2ddeg", l+1, n);
         fprintf(f, ", FC[%.2d].Nc@incl=%.2ddeg", l+1, n);
         fprintf(f, ", FC[%.2d].ang_dist@incl=%.2ddeg", l+1, n);
      }
   }
   fprintf(f, "\n");
   for (Nsat=1; Nsat<=NSAT; Nsat++)
   {
      fprintf(f, "%d", Nsat);
      for (n=1; n<=180; n++)
      {
         for (l=0; l<10; l++)
         {
            fprintf(f, ", %d", No[Nsat][l][n]);
            fprintf(f, ", %d", Nso[Nsat][l][n]);
            fprintf(f, ", %d", Nc[Nsat][l][n]);
            fprintf(f, ", %f", ang_dist[Nsat][l][n]);
         }
      }
      fprintf(f, "\n");
   }
   fclose(f);
}

int main(void)
{
   int n;
   for (n=1; n<=180; n++)
      read_csv(n);
   write_csv();
   return 0;
}
