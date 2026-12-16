#include <pthread.h>
#include <stdio.h>
#include "plink_common.h"
// defined as a macro since type of idx can vary; might want a debug
// compilation mode which performs type-checking, though
#define EXTRACT_2BIT_GENO(ulptr, idx) (((ulptr)[(idx) / BITCT2] >> (2 * ((idx) % BITCT2))) & 3)


#define NUM_THREADS 8
int bjk_m; // num of replicates
int bjk_d; // num of removed

int main () {
    // bjk_m = 500;
    // bjk_d = 20;
    // pthread_t threads[NUM_THREADS];
    
    // for (int i = 0; i < NUM_THREADS; i++) {
    //     threads[i] = bjk_calculate(bjk_d, bjk_m);
    // }
    // for (int i = 0; i < NUM_THREADS; i++) {
    //     int exit_status;
    //     pthread_join(threads[i], &exit_status);
    // }
}

int bjk_calculate(int geno_d, int geno_m) {

}

int linear_regression () {

}