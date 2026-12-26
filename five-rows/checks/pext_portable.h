#ifndef NASH_PEXT_PORTABLE
#define NASH_PEXT_PORTABLE
/* Displayed 64-bit bit-gather used by screen.inc and sh40.inc.
   A bit in source is copied if and only if its position is set in mask. */
static inline unsigned long long seven_pext(unsigned long long source, unsigned long long mask) {
    unsigned long long y=0, b=1;
    while(mask) {
        unsigned long long a=mask&(-mask);
        if(source&a)y|=b;
        b<<=1;
        mask^=a;
    }
    return y;
}
#define __builtin_ia32_pext_di(source,mask) seven_pext((source),(mask))
#define __builtin_ia32_pext_si(source,mask) ((unsigned int)seven_pext((unsigned int)(source),(unsigned int)(mask)))
#endif
