/***********************************************************************
*           All Copyright Reserved!                                    *
*                                                                      *
*  Prog:    STRUCTMATCH                                                *
*  Version: version 1.0                                                *
*  Author:  Sergio M. Santos                                           *
*                                                                      *
*  Department of Chemistry                                             *
*  University of Aveiro                                                *
*  Aveiro, Portugal                                                    *
*  November, 2007                                                      *
***********************************************************************/

#include "common.h"
#include "define.h"
#include "atom.h"
#include "common.c"
#define MAXPATHATOMNUM 5000

int i;
int refatomnum = 0;
int unsatomnum = 0;
int refbondnum = 0;
int unsbondnum = 0;
int overflow_flag = 0;
int refselectnum, unsselectnum;
int *refselectelement, *unsselectelement;
int refpathindex, unspathindex;
int refcount, unscount;
int *sortindex;

double *refpathscore;
double *unspathscore;
double refsum, unssum;
double sum;

char line[MAXCHAR];
char reffilename[MAXCHAR];
char unsfilename[MAXCHAR];
char sorfilename[MAXCHAR];
char refform[5 * MAXCHAR];
char unsform[5 * MAXCHAR];

ATOM *refatom, *unsatom;
BOND *refbond, *unsbond;
MOLINFO refminfo, unsminfo;
CONTROLINFO refcinfo, unscinfo;
FILE *fpin;
FILE *fpout;

/*================================================================================*/
void refscorepath(ATOM ratm[], int refselectnum, int rstartnum)
{
	int ri, rj, rk;
	int rstart;
	double rscore;
	int rresetindex;

	rstart = -1;
	rresetindex = -1;
	refselectelement[refselectnum++] = rstartnum;

	for (ri = 0; ri < 6; ri++)
	{
		if (ratm[rstartnum].con[ri] == -1)
		{
			rscore = 0.0;
			//printf("REF:"); /*******test*******/
			for (rj = 0; rj < refselectnum; rj++)
			{
				//printf("%5d ", refselectelement[rj]+1); /*******test*******/
				rscore +=
					(rj + 1) * 0.11 +
					ratm[refselectelement[rj]].atomicnum * 0.08;
			}

			refpathscore[refpathindex++] = rscore;
			refcount++;
			if (refcount == MAXPATHATOMNUM)
			{
				refcount = 0;
				printf("\nThe number of the path atoms exceeds MAXPATHATOMNUM. Extend the size and reallocate the memory");

				refpathscore = (double *)realloc(refpathscore, (refpathindex + MAXPATHATOMNUM) * sizeof(double));

				if (refpathscore == NULL)
				{
					fprintf(stderr, " reallocate memory for refpathscore failed\n");
					exit(0);
				}
			}
			//printf("%8.4lf\n", rscore); /*******test*******/
			return;
		}
		rstart = ratm[rstartnum].con[ri];
		for (rk = 0; rk < refselectnum; rk++)
			if (rstart == refselectelement[rk])
			{
				rresetindex = 1;
				break;
			}
		if (rresetindex == 1)
		{
			rresetindex = -1;
			continue;
		}
		if (rstart == -1)
			return;
		refscorepath(ratm, refselectnum, rstart);
	}
}

/*================================================================================*/
void unsscorepath(ATOM uatm[], int unsselectnum, int ustartnum)
{
	int ui, uj, uk;
	int ustart;
	double uscore;
	int uresetindex;

	ustart = -1;
	uresetindex = -1;
	unsselectelement[unsselectnum++] = ustartnum;

	for (ui = 0; ui < 6; ui++)
	{
		if (uatm[ustartnum].con[ui] == -1)
		{
			uscore = 0.0;
			//printf("UNS:"); /*******test*******/
			for (uj = 0; uj < unsselectnum; uj++)
			{
				//printf("%5d ", unsselectelement[uj]+1); /*******test*******/
				uscore +=
					(uj + 1) * 0.11 +
					uatm[unsselectelement[uj]].atomicnum * 0.08;
			}

			unspathscore[unspathindex++] = uscore;
			unscount++;
			if (unscount == MAXPATHATOMNUM)
			{
				unscount = 0;
				printf("\nThe number of the path atoms exceeds MAXPATHATOMNUM. Extend the size and reallocate the memory");

				unspathscore = (double *)realloc(unspathscore, (unspathindex + MAXPATHATOMNUM) * sizeof(double));

				if (unspathscore == NULL)
				{
					fprintf(stderr, " reallocate memory for unspathscore failed\n");
					exit(0);
				}
			}
			//printf("%8.4lf\n", uscore); /*******test*******/
			return;
		}
		ustart = uatm[ustartnum].con[ui];
		for (uk = 0; uk < unsselectnum; uk++)
			if (ustart == unsselectelement[uk])
			{
				uresetindex = 1;
				break;
			}
		if (uresetindex == 1)
		{
			uresetindex = -1;
			continue;
		}
		if (ustart == -1)
			return;
		unsscorepath(uatm, unsselectnum, ustart);
	}
}

/*================================================================================*/
void sort(double array[], int elemnum)
{
	int i, j;
	double tmp;

	sum = 0;

	for (i = 0; i < elemnum; i++)
		for (j = i + 1; j < elemnum; j++)
		{
			if (array[j] < array[i])
			{
				tmp = array[i];
				array[i] = array[j];
				array[j] = tmp;
			}
		}

	for (i = 0; i < elemnum; i++)
		sum = sum + array[i];
}

/*================================================================================*/
void match(void)
{
	int i, j, k, tmp;
	int equalflag;

	for (i = 0; i < refatomnum; i++)
	{
		sortindex[i] = i;
		refselectelement[i] = -1;
		unsselectelement[i] = -1;
	}

	for (i = 0; i < refatomnum; i++)
	{
		equalflag = 1;
		refselectnum = 0;
		refpathindex = 0;
		refsum = 0;
		refcount = 0;
		refscorepath(refatom, 0, i);
		sort(refpathscore, refpathindex);
		refsum = sum;
		for (j = i; j < refatomnum; j++)
		{
			unsselectnum = 0;
			unspathindex = 0;
			unssum = 0;
			unscount = 0;
			//printf("\nComparing Refatom(%d)(%d)(%s) with Unsatom(%d)(%d)(%s)\n",i+1,refatom[i].atomicnum,refatom[i].name,sortindex[j]+1,unsatom[sortindex[j]].atomicnum,unsatom[sortindex[j]].name);
			if ((refatom[i].atomicnum != unsatom[sortindex[j]].atomicnum) && (j == refatomnum - 1))
			{
				//printf("(%d)(%s)atnum(%d) != (%d)(%s)atnum(%d)\n",i+1,refatom[i].name,refatom[i].atomicnum,sortindex[j]+1,unsatom[sortindex[j]].name,unsatom[sortindex[j]].atomicnum);
				fprintf(stderr, "A FATAL ERROR HAS OCCURED.\n\n"
								"Atom %d in REFERENCE structure HAS NO equivalent\n"
								"in UNSORTED structure.\n"
								"STRUCTMATCH is now quiting.\n",
						i + 1);
				exit(0);
			}

			if (refatom[i].atomicnum != unsatom[sortindex[j]].atomicnum)
			{
				//printf("(%d)(%s)atnum(%d) != (%d)(%s)atnum(%d)\n",i+1,refatom[i].name,refatom[i].atomicnum,sortindex[j]+1,unsatom[sortindex[j]].name,unsatom[sortindex[j]].atomicnum);
				continue;
			}

			//printf("\nComparing Refatom(%d)(%d)(%s) with Unsatom(%d)(%d)(%s)\n",i+1,refatom[i].atomicnum,refatom[i].name,sortindex[j]+1,unsatom[sortindex[j]].atomicnum,unsatom[sortindex[j]].name);
			//printf("YES j(%d)=%d\n",i+1,j+1);

			unsscorepath(unsatom, 0, sortindex[j]);
			sort(unspathscore, unspathindex);
			unssum = sum;
			//printf("refsum=%f,unssum=%f\n",refsum,unssum);
			//printf("refpathindex=%d,unspathindex=%d\n",refpathindex,unspathindex);

			if ((refpathindex == unspathindex) && (refsum == unssum))
			{
				for (k = 0; k < refpathindex; k++)
				{
					if (refpathscore[k] != unspathscore[k])
					{
						equalflag = 0;
						break;
					}
				}
				if (equalflag == 1)
				{
					tmp = sortindex[i];
					sortindex[i] = sortindex[j];
					sortindex[j] = tmp;
					//for (m = 0; m < refatomnum; m++)
					//    printf("%d ",sortindex[m]+1);
					//printf("\n");
					break;
				}
			}
			if ((equalflag == 0) && (j == refatomnum - 1))
			{
				fprintf(stderr, "\nA FATAL ERROR HAS OCCURED.\n\n"
								"Atom %d in REFERENCE structure HAS NO equivalent\n"
								"in UNSORTED structure.\n"
								"STRUCTMATCH is now quiting.\n",
						i + 1);
				exit(0);
			}
		}
	}
}

/*================================================================================*/
void summary(void)
{
	if ((fpout = fopen("STRUCTMATCH.LOG", "w")) == NULL)
	{
		fprintf(stderr, "Cannot open file %s, exit\n", "STRUCTMATCH.LOG");
		return;
	}
	fprintf(fpout, "  +-----------------------------------------------------------------+\n"
				   "  |                                                                 |\n"
				   "  |  STRUCTMATCH - Automatic ordering of an .ac format structure    |\n"
				   "  |                relatively to an .ac reference                   |\n"
				   "  |                                                                 |\n"
				   "  |                                                                 |\n"
				   "  |  Version: 1.0                                                   |\n"
				   "  |  Author:  (C) Sergio M. Santos                                  |\n"
				   "  |  email:   sergio.santos@ua.pt                                   |\n"
				   "  |                                                                 |\n"
				   "  |  Department of Chemistry                                        |\n"
				   "  |  University of Aveiro                                           |\n"
				   "  |  Aveiro, Portugal                                               |\n"
				   "  |  November 2007                                                  |\n"
				   "  +-----------------------------------------------------------------+\n\n\n");

	fprintf(fpout, "  INPUT DATA:\n"
				   "  -------------------------------------------------------------------\n"
				   "  Reference structure file name:  %s\n"
				   "                        Formula:  %s\n\n"
				   "  Unsorted  structure file name:  %s\n"
				   "                        Formula:  %s\n\n"
				   "  Output    structure file name:  %s\n"
				   "  -------------------------------------------------------------------\n\n\n",
			reffilename, refform, unsfilename, unsform, sorfilename);

	fprintf(fpout, "  OUTPUT DATA:\n"
				   "  REFERENCE                             UNSORTED\n"
				   "  -------------------------------------------------------------------\n"
				   "  AtNum.   Name     ID.                 AtNum.   Name     ID.\n"
				   "  -------------------------------------------------------------------\n");

	for (i = 0; i < refatomnum; i++)
		fprintf(fpout, "   %-9d%-9s%-9d           %-9d%-9s%-9d\n",
				refatom[i].atomicnum, refatom[i].name, i + 1, unsatom[sortindex[i]].atomicnum,
				unsatom[sortindex[i]].name, sortindex[i] + 1);
	fprintf(fpout, "  -------------------------------------------------------------------\n");
}

/*================================================================================*/
int rac(char *filename, int *atomnum, ATOM *atom, int *bondnum,
		BOND *bond, CONTROLINFO *cinfo, MOLINFO *minfo)
{
	int index;
	int tmpint, tmpint1, tmpint2, tmpint3;
	double tmpf1, tmpf2, tmpf3, tmpf4;
	int numatom;
	int numbond;
	int terindex;
	int overflow_flag = 0;
	FILE *fpin;
	char line[MAXCHAR];
	char tmpchar[MAXCHAR];
	if ((fpin = fopen(filename, "r")) == NULL)
	{
		fprintf(stderr, "Cannot open file %s, exit\n", filename);
		exit(0);
	}
	initial((*cinfo).maxatom, atom, (*minfo).resname);
	numatom = 0;
	numbond = 0;
	(*cinfo).bpindex = 0;
	terindex = -1;
	for (;;)
	{
		if (fgets(line, MAXCHAR, fpin) == NULL)
		{
			/*       printf("\nFinished reading %s file.", filename); */
			break;
		}
		if (strncmp("TER", line, 3) == 0)
		{
			terindex = 1;
			continue;
		}
		if (strncmp("ATOM", line, 4) == 0)
		{
			if (overflow_flag == 0)
			{
				if (line[12] != ' ')
					index = 12;
				else
					index = 13;
				atom[numatom].name[0] = line[index];
				atom[numatom].name[1] = line[index + 1];
				atom[numatom].name[2] = line[index + 2];
				atom[numatom].name[3] = line[index + 3];
				atom[numatom].name[4] = '\0';
				index = 17;
				if ((*cinfo).rnindex == 0)
				{
					atom[numatom].aa[0] = line[index];
					atom[numatom].aa[1] = line[index + 1];
					atom[numatom].aa[2] = line[index + 2];
					atom[numatom].aa[3] = line[index + 3];
					atom[numatom].aa[4] = '\0';
				}
				if (line[21] != ' ')
					atom[numatom].chain[0] = line[21];
				if (terindex == 1)
				{
					atom[numatom].ter = terindex;
					/*the first atom followed after TER line has terindex of 1*/
					terindex = -1;
				}
				sscanf(&line[22], "%d%lf%lf%lf%lf%s",
					   &tmpint, &tmpf1, &tmpf2, &tmpf3, &tmpf4, tmpchar);
				atom[numatom].x = tmpf1;
				atom[numatom].y = tmpf2;
				atom[numatom].z = tmpf3;
				atom[numatom].charge = tmpf4;
				strcpy(atom[numatom].ambername, tmpchar);
			}
			numatom++;
			if (numatom >= (*cinfo).maxatom && overflow_flag == 0)
			{
				printf("\nThe atom number exceeds the MAXATOM, reallocate memory");
				overflow_flag = 1;
			}
		}
		if (strncmp("BOND", line, 4) == 0)
		{
			if (overflow_flag == 0)
			{
				sscanf(&line[4], "%d%d%d%d", &tmpint, &tmpint1,
					   &tmpint2, &tmpint3);
				tmpint1--;
				tmpint2--;
				atom[tmpint1].con[atom[tmpint1].connum++] = tmpint2;
				atom[tmpint2].con[atom[tmpint2].connum++] = tmpint1;

				bond[numbond].bondi = tmpint1;
				bond[numbond].bondj = tmpint2;
				bond[numbond].type = tmpint3;
				if (tmpint3 == 0)
					(*cinfo).bpindex = 1;
			}
			numbond++;
			if (numbond >= (*cinfo).maxbond && overflow_flag == 0)
			{
				printf("\nThe bond number exceeds the MAXBOND, reallocate memory");
				overflow_flag = 1;
			}
		}
		if (strncmp("CHARGE", line, 6) == 0)
		{
			sscanf(&line[6], "%lf", &(*minfo).dcharge);
			sscanf(&line[18], "%d", &(*minfo).icharge);
		}
	}
	*atomnum = numatom;
	*bondnum = numbond;
	fclose(fpin);
	return overflow_flag;
}

/*================================================================================*/
void wpdb(char *filename, int atomnum, ATOM ratom[], ATOM uatom[], int *index)
{
	FILE *fpout;
	int i;
	if ((fpout = fopen(filename, "w")) == NULL)
	{
		fprintf(stderr, "Cannot open file %s, exit\n", filename);
		exit(1);
	}
	fprintf(fpout, "REMARK PDB file generated by STRUCTMATCH\n");
	for (i = 0; i < atomnum; i++)
		fprintf(fpout, "ATOM%7d  %-4s%-4s%5d%12.3f%8.3f%8.3f %10.4f\n",
				i + 1, ratom[i].name, uatom[index[i]].aa, uatom[index[i]].resno,
				uatom[index[i]].x, uatom[index[i]].y, uatom[index[i]].z, uatom[index[i]].charge);
	fclose(fpout);
}

/*================================================================================*/
int main(int argc, char *argv[])
{

	if (strcmp(COLORTEXT, "YES") == 0 || strcmp(COLORTEXT, "yes") == 0)
	{
		if (argc == 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "-H") == 0))
		{
			printf("\n[31mUsage: structmatch -ref[0m reference structure file name (ac format)\n"
				   "[31m                   -uns[0m unsorted  structure file name (ac format)\n"
				   "[31m                   -o[0m   sorted file format (pdb format)\n");
			exit(0);
		}
		if (argc != 7)
		{
			printf("\n[31mUsage: structmatch -ref[0m reference structure file name (ac format)\n"
				   "[31m                   -uns[0m unsorted  structure file name (ac format)\n"
				   "[31m                   -o[0m   sorted file format (pdb format)\n");
			exit(0);
		}
	}
	else
	{
		if (argc == 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "-H") == 0))
		{
			printf("\nUsage: structmatch -ref reference structure file name (ac format)\n");
			printf("                   -uns unsorted  structure file name (ac format)\n");
			printf("                   -o   sorted file format (pdb format)\n");
			exit(0);
		}
		if (argc != 7)
		{
			printf("\nUsage: structmatch -ref reference structure file name (ac format)\n");
			printf("                   -uns unsorted  structure file name (ac format)\n");
			printf("                   -o   sorted file format (pdb format)\n");
			exit(0);
		}
	}

	for (i = 1; i < argc; i += 2)
	{
		if (strcmp(argv[i], "-ref") == 0)
			strcpy(reffilename, argv[i + 1]);
		if (strcmp(argv[i], "-uns") == 0)
			strcpy(unsfilename, argv[i + 1]);
		if (strcmp(argv[i], "-o") == 0)
			strcpy(sorfilename, argv[i + 1]);
	}

	if ((strstr(reffilename, ".ac") == NULL) && (strstr(reffilename, ".AC") == NULL))
	{
		fprintf(stderr, "\n     ATTENTION: Input reference structure \"%s\" is not in ac format.\n", reffilename);
		exit(0);
	}
	if ((strstr(unsfilename, ".ac") == NULL) && (strstr(unsfilename, ".AC") == NULL))
	{
		fprintf(stderr, "\n     ATTENTION: Input unsorted structure \"%s\" is not in ac format.\n", unsfilename);
		exit(0);
	}

	/* For reference structure ************************************************/
	default_minfo(&refminfo);
	default_cinfo(&refcinfo);

	refatom = (ATOM *)malloc(sizeof(ATOM) * refcinfo.maxatom);
	if (refatom == NULL)
	{
		fprintf(stderr, "memory allocation error for *refatom\n");
		exit(0);
	}

	refbond = (BOND *)malloc(sizeof(BOND) * refcinfo.maxbond);

	if (refbond == NULL)
	{
		fprintf(stderr, "memory allocation error for *refbond\n");
		exit(0);
	}

	overflow_flag =
		rac(reffilename, &refatomnum, refatom, &refbondnum, refbond, &refcinfo, &refminfo);

	if (overflow_flag)
	{
		refcinfo.maxatom = refatomnum + 20;
		refcinfo.maxbond = refbondnum + 20;
		free(refatom);
		free(refbond);
		refatom = (ATOM *)malloc(sizeof(ATOM) * refcinfo.maxatom);
		if (refatom == NULL)
		{
			fprintf(stderr, "memory allocation error for *refatom\n");
			exit(0);
		}
		refbond = (BOND *)malloc(sizeof(BOND) * refcinfo.maxbond);
		if (refbond == NULL)
		{
			fprintf(stderr, "memory allocation error for *refbond\n");
			exit(0);
		}
		overflow_flag =
			rac(reffilename, &refatomnum, refatom, &refbondnum, refbond, &refcinfo, &refminfo);
	}

	atomicnum(refatomnum, refatom);
	adjustatomname(refatomnum, refatom);
	formula(refatomnum, refatom, refform);

	refselectelement = (int *)malloc(sizeof(int) * refatomnum);
	if (refselectelement == NULL)
	{
		fprintf(stderr, "memory allocation error for *refselectelement\n");
		exit(0);
	}

	refpathscore = (double *)malloc(sizeof(double) * MAXPATHATOMNUM);
	if (refpathscore == NULL)
	{
		fprintf(stderr, "memory allocation error for *refpathscore\n");
		exit(0);
	}

	/* For unsorted structure *************************************************/
	default_minfo(&unsminfo);
	default_cinfo(&unscinfo);

	unsatom = (ATOM *)malloc(sizeof(ATOM) * unscinfo.maxatom);
	if (unsatom == NULL)
	{
		fprintf(stderr, "memory allocation error for *unsatom\n");
		exit(0);
	}

	unsbond = (BOND *)malloc(sizeof(BOND) * unscinfo.maxbond);

	if (unsbond == NULL)
	{
		fprintf(stderr, "memory allocation error for *unsbond\n");
		exit(0);
	}

	overflow_flag =
		rac(unsfilename, &unsatomnum, unsatom, &unsbondnum, unsbond, &unscinfo, &unsminfo);

	if (overflow_flag)
	{
		unscinfo.maxatom = unsatomnum + 20;
		unscinfo.maxbond = unsbondnum + 20;
		free(unsatom);
		free(unsbond);
		unsatom = (ATOM *)malloc(sizeof(ATOM) * unscinfo.maxatom);
		if (unsatom == NULL)
		{
			fprintf(stderr, "memory allocation error for *unsatom\n");
			exit(0);
		}
		unsbond = (BOND *)malloc(sizeof(BOND) * unscinfo.maxbond);
		if (unsbond == NULL)
		{
			fprintf(stderr, "memory allocation error for *unsbond\n");
			exit(0);
		}
		overflow_flag =
			rac(unsfilename, &unsatomnum, unsatom, &unsbondnum, unsbond, &unscinfo, &unsminfo);
	}

	atomicnum(unsatomnum, unsatom);
	adjustatomname(unsatomnum, unsatom);
	formula(unsatomnum, unsatom, unsform);

	unsselectelement = (int *)malloc(sizeof(int) * unsatomnum);
	if (unsselectelement == NULL)
	{
		fprintf(stderr, "memory allocation error for *unsselectelement\n");
		exit(0);
	}

	unspathscore = (double *)malloc(sizeof(double) * MAXPATHATOMNUM);
	if (unspathscore == NULL)
	{
		fprintf(stderr, "memory allocation error for *unspathscore\n");
		exit(0);
	}

	/* Start structure comparision ********************************************/

	if (refatomnum != unsatomnum)
	{
		fprintf(stderr, "\n     The number of atoms of the reference structure (%d) is different\n"
						"     of the number of atoms of the unsorted structure (%d).\n"
						"     STRUCTMATCH is now exiting.\n\n",
				refatomnum, unsatomnum);
		exit(0);
	}

	if (strcmp(refform, unsform) != 0)
	{
		fprintf(stderr, "\n     The molecular formula of reference structure (%s)\n"
						"     is different of the molecular formula of the\n"
						"     unsorted structure (%s).\n"
						"     STRUCTMATCH is now exiting.\n\n",
				refform, unsform);
		exit(0);
	}

	sortindex = (int *)malloc(sizeof(int) * refatomnum);
	if (sortindex == NULL)
	{
		fprintf(stderr, "memory allocation error for *sortindex\n");
		exit(0);
	}

	match();
	summary();
	wpdb(sorfilename, unsatomnum, refatom, unsatom, sortindex);
	printf("\n\tALL DONE\n");

	return (0);
}
