/* Private, deterministic per-context scheduling policy. No LIS dependency. */
#ifndef FEA_SIGNED_ADAPT_H
#define FEA_SIGNED_ADAPT_H
#include <math.h>
#include <stdbool.h>
typedef struct {
    double ca_ratio;
    unsigned int streak, cooldown;
    bool ready;
} fsa_policy;
/* Refresh the CA observation at least once per four nonzero successful applies. */
static inline bool fsa_due(const fsa_policy *p)
{
    return p->ready && p->cooldown==0 && p->streak<3;
}
static inline double fsa_limit(const fsa_policy *p)
{
    return fmin(.3,fmax(1e-4,2*p->ca_ratio));
}
static inline bool fsa_accept(const fsa_policy *p,double ratio)
{
    return fsa_due(p) && isfinite(ratio) && ratio>=0 && ratio<=fsa_limit(p);
}
static inline void fsa_spai_success(fsa_policy *p){p->streak++;}
/* Update only after the actual CA residual has been independently checked.
 * A rejected SPAI trial is followed by two additional CA-only applications. */
static inline void fsa_ca_success(fsa_policy *p,double ratio,bool rejected)
{
    p->ready=isfinite(ratio)&&ratio>=0&&ratio<1;
    p->ca_ratio=p->ready?ratio:1;
    p->streak=0;
    if(rejected)p->cooldown=2;
    else if(p->cooldown)p->cooldown--;
}
#endif
