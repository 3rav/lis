/* Export a single shared node-major Q1 CSR and orthonormal RBM fixture. */
#ifdef HAVE_CONFIG_H
#include "lis_config.h"
#endif
#include "lis.h"
#include "../fea_vector_amg/fea_q1.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
struct entry{int col;double val;};
static int cmp(const void *a,const void *b){
    int x=((const struct entry*)a)->col,y=((const struct entry*)b)->col;return (x>y)-(x<y);
}
int main(int argc,char **argv){
    int dim,side,nodes,n,i,j,c,k,p[3],nm,len,old,ac=1,rc=1;
    double *mem=NULL,*truth,*rhs,*q,s,xyz[3];LIS_MATRIX A=NULL;
    char *av[]={argv[0],NULL},**args=av;FILE *out=NULL;struct entry row[81];
    if(argc!=4)return 2;
    dim=atoi(argv[1]);side=atoi(argv[2]);
    if((dim!=2&&dim!=3)||side<4||side>128||(dim==3&&side>32)||sizeof(LIS_INT)!=4||sizeof(LIS_SCALAR)!=8)return 2;
    nodes=side*side*(dim==3?side:1);n=nodes*dim;nm=dim==2?3:6;
    if(lis_initialize(&ac,&args))return 2;
    if(fea_q1_build(dim,side,nodes,&A))goto done;
    mem=calloc((size_t)(2+nm)*n,sizeof(double));if(!mem)goto done;
    truth=mem;rhs=truth+n;q=rhs+n;
    for(i=0;i<n;i++){
        c=i%dim;fea_q1_coords(i/dim,side,dim,p);
        for(j=0;j<3;j++)xyz[j]=(double)p[j]/(side-1)-0.5;
        if(!p[0])continue;
        truth[i]=(1.0+0.1*c)*sin(0.13*p[0]+0.07*p[1]+0.03*p[2]);q[c*n+i]=1;
        if(dim==2)q[2*n+i]=c==0?-xyz[1]:xyz[0];
        else{
            q[3*n+i]=c==0?0:c==1?-xyz[2]:xyz[1];
            q[4*n+i]=c==0?xyz[2]:c==1?0:-xyz[0];
            q[5*n+i]=c==0?-xyz[1]:c==1?xyz[0]:0;
        }
    }
    for(j=0;j<nm;j++){
        for(k=0;k<j;k++){
            s=0;for(i=0;i<n;i++)s+=q[j*n+i]*q[k*n+i];
            for(i=0;i<n;i++)q[j*n+i]-=s*q[k*n+i];
        }
        s=0;for(i=0;i<n;i++)s=hypot(s,q[j*n+i]);
        if(s<1e-12||!isfinite(s))goto done;
        for(i=0;i<n;i++)q[j*n+i]/=s;
    }
    out=fopen(argv[3],"w");if(!out)goto done;
    fprintf(out,"%d %d %d %d %d\n",dim,side,n,(int)A->nnz,nm);
    for(i=0;i<n;i++){
        old=(i%dim)*nodes+i/dim;len=0;
        for(k=A->ptr[old];k<A->ptr[old+1];k++){
            if(len==81)goto done;
            j=A->index[k];row[len].col=(j%nodes)*dim+j/nodes;row[len++].val=A->value[k];
        }
        qsort(row,(size_t)len,sizeof(*row),cmp);fprintf(out,"%d",len);s=0;
        for(k=0;k<len;k++){fprintf(out," %d %.17g",row[k].col,row[k].val);s+=row[k].val*truth[row[k].col];}
        rhs[i]=s;fputc('\n',out);
    }
    for(i=0;i<n;i++){
        fprintf(out,"%.17g %.17g",rhs[i],truth[i]);
        for(j=0;j<nm;j++)fprintf(out," %.17g",q[j*n+i]);fputc('\n',out);
    }
    rc=ferror(out)?1:0;
done:
    if(out&&fclose(out))rc=1;
    free(mem);if(A)lis_matrix_destroy(A);lis_finalize();return rc;
}
