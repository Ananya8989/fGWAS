#include <pthread.h>
#include <stdio.h>
#include "plink_common.h"
#include <stdio.h>
#include <stdbool.h>

// defined as a macro since type of idx can vary; might want a debug
// compilation mode which performs type-checking, though
#define EXTRACT_2BIT_GENO(ulptr, idx) (((ulptr)[(idx) / BITCT2] >> (2 * ((idx) % BITCT2))) & 3) // Macro from plink 1.9

// vals from plink 1.9
uintptr_t num_bytes_SNP_geno;
uintptr_t index_last_word;
uintptr_t bit_mask;
int fam_size_unfiltered;

#define NUM_THREADS 8
int bjk_m; // num of replicates
int bjk_d; // num of removed
bool blkjck;
bool cluster;
char* covariates;
char* bfile_name;



int main (int argc, char* argv[]) {
    if (argc < 6) {
        exit(1); // should not happen but just in case
    }
    bjk_m = argv[0]; // from bash file, user input passed to main
    bjk_d = argv[1];
    bfile_name = argv[2];
    covariates = argv[3];
    blkjck = argv[4];
    cluster = argv[5];

    pthread_t threads[NUM_THREADS];
    
    for (int i = 0; i < NUM_THREADS; i++) {
        threads[i] = bjk_calculate(bjk_d, bjk_m);
    }
    for (int i = 0; i < NUM_THREADS; i++) {
        int exit_status;
        pthread_join(threads[i], &exit_status);
    }
    exit(0);
}

int bjk_calculate(int geno_d, int geno_m) {

}

int linear_regression () {
    
}

void load_raw_geno (char* file_name) {
    FILE* geno_file = fopen(file_name, "rb");
    int fam_size = (fam_size_unfiltered + 3 )/ 4;
    intptr_t * buffer = malloc (fam_size*2); // 2 bytes per geno
    while (!load_raw2(num_bytes_SNP_geno, index_last_word, bit_mask, geno_file, buffer)) {
        
    }
}

int read_fam (char* file_name) {
    FILE* fam_file = fopen(file_name, "rb");
    char* line; 
    fgets(line, 128000, fam_file); // 128000 is max line size, but should get a line in fam file
    while (line) {
        fgets(line, 128000, fam_file);
        fam_size_unfiltered++;
    }
}