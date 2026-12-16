#include "fea_signed_adapt.h"
#include <stdio.h>
#define CHECK(x) do{if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);return 1;}}while(0)
int main(void)
{
    fsa_policy p={0};
    CHECK(!fsa_due(&p));
    fsa_ca_success(&p,.01,false);
    CHECK(fsa_due(&p)&&fabs(fsa_limit(&p)-.02)<1e-15);
    CHECK(fsa_accept(&p,.02)&&!fsa_accept(&p,.02001));
    CHECK(!fsa_accept(&p,NAN)&&!fsa_accept(&p,INFINITY)&&!fsa_accept(&p,-1));
    for(int i=0;i<3;i++){CHECK(fsa_due(&p));fsa_spai_success(&p);}
    CHECK(!fsa_due(&p));fsa_ca_success(&p,.2,false);CHECK(fsa_limit(&p)==.3);
    CHECK(!fsa_accept(&p,.31));fsa_ca_success(&p,.02,true);
    CHECK(!fsa_due(&p)&&p.cooldown==2);
    fsa_ca_success(&p,.02,false);CHECK(!fsa_due(&p)&&p.cooldown==1);
    fsa_ca_success(&p,1e-9,false);CHECK(fsa_due(&p)&&fsa_limit(&p)==1e-4);
    fsa_ca_success(&p,NAN,false);CHECK(!fsa_due(&p));
    unsigned long ca=0,sp=0,rejected=0;
    for(unsigned int seed=1;seed<=256;seed++){
        fsa_policy q={0};unsigned int rng=seed;unsigned int streak=0;
        for(int k=0;k<200;k++){
            rng=1664525u*rng+1013904223u;
            double ratio=(rng%1000)/1000.;bool due=fsa_due(&q);
            if(due&&fsa_accept(&q,ratio)){
                fsa_spai_success(&q);sp++;streak++;CHECK(streak<=3);
            }else{
                if(due)rejected++;
                fsa_ca_success(&q,.01+.2*ratio,due);ca++;streak=0;
            }
            CHECK(q.streak<=3&&q.cooldown<=2);
        }
    }
    CHECK(ca+sp==51200&&ca>0&&sp>0&&rejected>0);
    printf("SIGNED_ADAPT PASS decisions=%lu ca=%lu spai=%lu rejected=%lu\n",ca+sp,ca,sp,rejected);
    return 0;
}
