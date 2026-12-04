/* Independent numerical ranking and permutation-invariance checks. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef int LIS_INT;
typedef struct { int n,*ptr,*index;double *value; } matrix;
typedef matrix *LIS_MATRIX;
enum {LIS_SUCCESS=0,LIS_OUT_OF_MEMORY=1,LIS_ERR_ILL_ARG=2};
#include "lis_ilut_bounded_reach.inc"
#include "lis_ilut_numeric_fill.inc"
#define CK(q) do {if(!(q)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#q);exit(1);}}while(0)
int main(void)
{
    /* Star at vertex 0 produces clique among 1,2,3. Row 3 has
     * mandatory 0 and optional 2,1. Candidate 1 is stronger than 2. */
    int ptr[]={0,4,6,8,10},idx[]={0,1,2,3,0,1,0,2,0,3};
    double v[]={10,8,0.01,5,7,10,0.02,10,4,10};
    matrix A={4,ptr,idx,v};
    int parent[4],mark[4],out[4],quota[4],i,m;
    int perm[]={0,2,1,3},inv[]={0,2,1,3};
    int p2[]={0,4,6,8,10},j2[]={0,1,2,3,0,1,0,2,0,3};
    double v2[]={10,.01,8,5,.02,10,7,10,4,10};
    matrix P={4,p2,j2,v2};
    lis_bounded_reach_plan br={0};nf_plan nf={0},pf={0};
    CK(!br_build(4,ptr,idx,parent,mark,&br));
    CK(!nf_build(&A,&nf));CK(!nf_build(&P,&pf));
    CK(nf_score(&A,&nf,NULL,NULL,3,1)>nf_score(&A,&nf,NULL,NULL,3,2));
    CK(nf_score(&A,&nf,perm,inv,3,2)==nf_score(&P,&pf,NULL,NULL,3,2));
    CK(nf_score(&A,&nf,perm,inv,3,1)==nf_score(&P,&pf,NULL,NULL,3,1));
    CK(!br_distribute(4,&br,parent,ptr,idx,2,mark,out,quota));
    CK(quota[0]+quota[1]+quota[2]+quota[3]==2);
    for(i=0;i<4;i++){mark[i]=-1;br.stamp[i]=-1;}
    m=br_row(&br,parent,ptr,idx,3,1,mark,out);CK(m==2&&out[0]==0&&out[1]==2);
    for(i=0;i<4;i++){mark[i]=-1;br.stamp[i]=-1;}
    m=nf_row(&A,&nf,NULL,NULL,&br,parent,ptr,idx,3,1,mark,out);
    CK(m==2&&out[0]==0&&out[1]==1);
    for(i=0;i<4;i++){mark[i]=-1;br.stamp[i]=-1;}
    m=nf_row(&A,&nf,perm,inv,&br,parent,ptr,idx,3,1,mark,out);
    CK(m==2&&out[0]==0&&out[1]==2);
    for(i=0;i<4;i++){mark[i]=-1;br.stamp[i]=-1;}
    m=nf_row(&A,&nf,NULL,NULL,&br,parent,ptr,idx,3,2,mark,out);
    CK(m==3&&out[0]==0&&out[1]==2&&out[2]==1);
    for(i=0;i<4;i++){mark[i]=-1;br.stamp[i]=-1;}
    m=nf_row(&A,&nf,NULL,NULL,&br,parent,ptr,idx,3,0,mark,out);CK(m==1&&out[0]==0);
    nf_destroy(&nf);nf_destroy(&pf);br_destroy(&br);
    puts("PASS numeric ranking, permutation, zero/full quotas and mandatory retention");
    return 0;
}
