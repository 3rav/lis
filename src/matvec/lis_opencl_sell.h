/* Shared real FP32/FP64, 32-bit-index SELL-C-sigma layout. LIS BSD license. */
#ifndef LIS_OPENCL_SELL_H
#define LIS_OPENCL_SELL_H
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>
#include <string.h>

typedef struct {
    int n,c,nslices,slots,nnz;
    int *offset,*row,*col,*csr_to_sell;
    double *value;
} lis_sell;
typedef struct { int row,len; } lis_sell_row;
/* Read once per OpenCL state. Unknown settings preserve the legacy order.
 * Auto is a tuning request, not an actual packed layout. */
enum { LIS_SELL_ORDER_ROW=0,LIS_SELL_ORDER_COLUMN=1,LIS_SELL_ORDER_AUTO=2 };
static inline int lis_sell_order_policy(const char *order)
{
    if(order && !strcmp(order,"column"))return LIS_SELL_ORDER_COLUMN;
    if(order && !strcmp(order,"auto"))return LIS_SELL_ORDER_AUTO;
    return LIS_SELL_ORDER_ROW;
}
static inline int lis_sell_order_matches(int request,int selected)
{
    return (selected==LIS_SELL_ORDER_ROW || selected==LIS_SELL_ORDER_COLUMN) &&
        (request==LIS_SELL_ORDER_AUTO || request==selected);
}
static inline void lis_sell_free(lis_sell *m)
{
    free(m->offset); free(m->row); free(m->col); free(m->value);
    free(m->csr_to_sell);
    *m=(lis_sell){0};
}
static inline int lis_sell_compare(const void *pa,const void *pb)
{
    const lis_sell_row *a=pa,*b=pb;
    if(a->len!=b->len) return a->len>b->len?-1:1;
    return (a->row>b->row)-(a->row<b->row);
}
/* Within an already length-sorted sigma window, reorder only equal-length
 * runs by mean column (descending), breaking ties by original row. Reuse
 * the length field as scratch; restore it before the padding pass. The
 * column sum fits uint64_t: at most INT_MAX entries of at most INT_MAX.
 * No column sorting, vector permutation, extra allocation or padding change.
 * A mean is a locality heuristic, not a hardware cache-size or hit-rate model. */
static inline void lis_sell_order_columns(lis_sell_row *rows,int count,
    const int *ptr,const int *idx)
{
    int first=0,last,i,j,len;
    while(first<count){
        len=rows[first].len;last=first+1;
        while(last<count && rows[last].len==len)++last;
        if(len && last-first>1){
            for(i=first;i<last;++i){
                uint64_t sum=0;int row=rows[i].row;
                for(j=ptr[row];j<ptr[row+1];++j)sum+=(uint64_t)idx[j];
                rows[i].len=(int)(sum/(uint64_t)len);
            }
            qsort(rows+first,(size_t)(last-first),sizeof(*rows),lis_sell_compare);
            for(i=first;i<last;++i)rows[i].len=len;
        }
        first=last;
    }
}
/* out must be zero initialized; failure leaves it empty. Input CSR remains
 * authoritative. Limit padding to 50% of nnz before allocating payload. */
static inline int lis_sell_pack_layout_ordered(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,int c,int sigma,int column_order)
{
    lis_sell m={0}; lis_sell_row *rows=NULL;
    int i,j,b,s,maxlen,old; size_t k,slots=0,limit;
    if(!out || out->offset || out->row || out->col || out->value || out->csr_to_sell ||
       n<=0 || nnz<=0 || !ptr || !idx ||
       (c!=16 && c!=32 && c!=64) || sigma<c || sigma%c ||
       ptr[0]!=0 || ptr[n]!=nnz) return 0;
    if((size_t)n>SIZE_MAX/sizeof(*rows) ||
       (size_t)n>SIZE_MAX/sizeof(int) ||
       (size_t)nnz>SIZE_MAX/sizeof(double) ||
       (size_t)nnz>SIZE_MAX/sizeof(int)) return 0;
    for(i=0;i<n;++i) if(ptr[i]<0 || ptr[i]>ptr[i+1] || ptr[i+1]>nnz) return 0;
    for(i=0;i<nnz;++i) if(idx[i]<0) return 0;
    m.n=n; m.c=c; m.nnz=nnz; m.nslices=1+(n-1)/c;
    if((size_t)m.nslices+1>SIZE_MAX/sizeof(int)) return 0;
    if((uint64_t)n*(sizeof(*rows)+2*sizeof(int))+
       2*((uint64_t)m.nslices+1)*sizeof(int)+(uint64_t)nnz*sizeof(int)>
       UINT64_C(128)*1024*1024) return 0;
    rows=malloc((size_t)n*sizeof(*rows));
    m.row=malloc((size_t)n*sizeof(int));
    m.offset=malloc(((size_t)m.nslices+1)*sizeof(int));
    if(!rows || !m.row || !m.offset) goto fail;
    for(i=0;i<n;++i) rows[i]=(lis_sell_row){i,ptr[i+1]-ptr[i]};
    for(b=0;b<n;b+=j) {
        j=n-b<sigma?n-b:sigma;
        qsort(rows+b,(size_t)j,sizeof(*rows),lis_sell_compare);
        if(column_order)lis_sell_order_columns(rows+b,j,ptr,idx);
    }
    limit=(size_t)nnz+(size_t)nnz/2;
    if(limit>INT_MAX) limit=INT_MAX;
    for(s=0;s<m.nslices;++s) {
        b=s*c; j=n-b<c?n-b:c; maxlen=0;
        for(i=0;i<j;++i) if(rows[b+i].len>maxlen) maxlen=rows[b+i].len;
        m.offset[s]=(int)slots;
        if((size_t)maxlen>(limit-slots)/(size_t)c) goto fail;
        slots+=(size_t)c*(size_t)maxlen;
    }
    if(!slots || slots>SIZE_MAX/sizeof(double) || slots>SIZE_MAX/sizeof(int)) goto fail;
    /* Conservative additional host packing plus device mirror bound. */
    if(2*(uint64_t)slots*(sizeof(int)+sizeof(double))+
       (uint64_t)nnz*sizeof(int)+(uint64_t)n*(sizeof(*rows)+2*sizeof(int))+
       2*((uint64_t)m.nslices+1)*sizeof(int)>UINT64_C(128)*1024*1024) goto fail;
    m.offset[m.nslices]=(int)slots; m.slots=(int)slots;
    m.col=malloc(slots*sizeof(int));
    m.csr_to_sell=malloc((size_t)nnz*sizeof(int));
    if(!m.col || !m.csr_to_sell) goto fail;
    for(k=0;k<slots;++k) m.col[k]=-1;
    for(i=0;i<n;++i) {
        old=rows[i].row; m.row[i]=old;
        k=(size_t)m.offset[i/c]+(size_t)(i%c);
        for(j=ptr[old];j<ptr[old+1];++j,k+=(size_t)c) {
            m.col[k]=idx[j]; m.csr_to_sell[j]=(int)k;
        }
    }
    free(rows); *out=m; return 1;
fail:
    free(rows); lis_sell_free(&m); return 0;
}
static inline int lis_sell_pack_layout(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,int c,int sigma)
{ return lis_sell_pack_layout_ordered(out,n,nnz,ptr,idx,c,sigma,0); }
/* The layout retains the conservative FP64 payload cap for both precisions.
 * Typed values are allocated only after the common layout succeeds. */
static inline int lis_sell_pack_ordered(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,const double *val,int c,int sigma,int column_order)
{
    int j;
    if(!val || !lis_sell_pack_layout_ordered(out,n,nnz,ptr,idx,c,sigma,column_order))return 0;
    out->value=calloc((size_t)out->slots,sizeof(double));
    if(!out->value){lis_sell_free(out);return 0;}
    for(j=0;j<nnz;++j)out->value[out->csr_to_sell[j]]=val[j];
    return 1;
}
static inline int lis_sell_pack(lis_sell *out,int n,int nnz,const int *ptr,
    const int *idx,const double *val,int c,int sigma)
{ return lis_sell_pack_ordered(out,n,nnz,ptr,idx,val,c,sigma,0); }
/* Refresh only after exact CSR row-pointer and column-index equality.
 * The packer owns the immutable, injective map; padding is initialized
 * once and never touched. Values may be zero or nonfinite, just as CSR.
 */
static inline void lis_sell_refresh_values(int nnz,const int *csr_to_sell,
    const double *csr_value,double *sell_value)
{
    int j;
    for(j=0;j<nnz;++j) sell_value[csr_to_sell[j]]=csr_value[j];
}
/* Slice-aligned partitions of the existing SELL layout. Estimate useful
 * bytes (including a gathered vector value per padded entry), not actual
 * cache lines or residency. Never increase GPU allocation. */
#define LIS_SELL_TILE_MAX 64
#define LIS_SELL_OFFSET_READ_MAX (UINT64_C(1)*1024*1024)
typedef struct {
    int count,checked;
    size_t first[LIS_SELL_TILE_MAX],rows[LIS_SELL_TILE_MAX];
} lis_sell_tiles;
static inline int lis_sell_tiles_plan(lis_sell_tiles *plan,int n,int c,int slots,
    const int *offset,size_t value_bytes,uint64_t budget)
{
    int s,nslices,count=0;
    size_t row=0,first=0;
    uint64_t used=0;
    if(!plan)return 0;
    plan->count=0;plan->checked=1;
    if(n<=0 || (c!=16 && c!=32 && c!=64) || slots<=0 || !offset ||
       (value_bytes!=4 && value_bytes!=8) || !budget)return 0;
    nslices=1+(n-1)/c;
    if(offset[0]!=0 || offset[nslices]!=slots)return 0;
    for(s=0;s<nslices;++s){
        size_t rows=(size_t)n-row<(size_t)c?(size_t)n-row:(size_t)c;
        uint64_t entries,bytes;
        if(offset[s]<0 || offset[s+1]<offset[s] || offset[s+1]>slots ||
           (offset[s+1]-offset[s])%c)return 0;
        entries=(uint64_t)(offset[s+1]-offset[s]);
        bytes=entries*(sizeof(int)+2*value_bytes)+rows*(sizeof(int)+value_bytes)+2*sizeof(int);
        if(bytes>budget)return 0;
        if(used>budget-bytes){
            if(count>=LIS_SELL_TILE_MAX-1)return 0;
            plan->first[count]=first;plan->rows[count++]=row-first;
            first=row;used=0;
        }
        used+=bytes;row+=rows;
    }
    plan->first[count]=first;plan->rows[count++]=row-first;
    plan->count=count;return count;
}
/* Bound the number of ordered dispatches. A tile is a range of complete
 * SELL slices, except for the natural tail. Budget estimates useful bytes,
 * not cache-line traffic or actual available hardware cache. */
#define LIS_SELL_MAX_TILES 64
typedef struct { size_t first,rows; } lis_sell_tile;
static inline uint64_t lis_sell_llc_budget(const char *v)
{
    uint64_t kib=0;
    if(!v || !*v)return 0;
    for(;*v;++v){
        if(*v<'0' || *v>'9')return 0;
        kib=10*kib+(unsigned)(*v-'0');
        if(kib>262144)return 0;
    }
    return kib*1024;
}
static inline int lis_sell_tile_plan(int n,int c,int slots,const int *offset,
    int nrhs,uint64_t budget,lis_sell_tile tiles[LIS_SELL_MAX_TILES])
{
    int s,nslices,count=0;
    size_t first=0,row=0;
    uint64_t used=0;
    if(n<=0 || (c!=16 && c!=32 && c!=64) || slots<=0 || !offset || !tiles ||
       nrhs<2 || nrhs>32 || !budget)return 0;
    nslices=1+(n-1)/c;
    if(offset[0]!=0 || offset[nslices]!=slots)return 0;
    for(s=0;s<nslices;++s){
        size_t rows=(size_t)n-row<(size_t)c?(size_t)n-row:(size_t)c;
        uint64_t bytes,entries;
        if(offset[s]<0 || offset[s+1]<offset[s] || offset[s+1]>slots ||
           (offset[s+1]-offset[s])%c)return 0;
        entries=(uint64_t)(offset[s+1]-offset[s]);
        bytes=entries*(sizeof(int)+sizeof(double)+(uint64_t)nrhs*sizeof(double))+
            rows*(sizeof(int)+(uint64_t)nrhs*sizeof(double))+2*sizeof(int);
        if(bytes>budget)return 0;
        if(used>budget-bytes){
            if(count>=LIS_SELL_MAX_TILES-1)return 0;
            tiles[count++]=(lis_sell_tile){first,row-first};first=row;used=0;
        }
        used+=bytes;row+=rows;
    }
    tiles[count++]=(lis_sell_tile){first,row-first};
    return count;
}
#endif
