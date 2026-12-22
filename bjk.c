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
int N;

#define NUM_THREADS 8
int bjk_m; // num of replicates
int bjk_d; // num of removed
bool blkjck;
bool cluster;
char* covariates;
char* bfile_name;
double sum_xy;
int sum_x2;
int sum_x;
double sum_y;
int m_slope;
int b_intercept;

double* clean_geno;
double* clean_pheno;

void bjk_clear() {
    num_bytes_SNP_geno, index_last_word, bit_mask = 0;
    fam_size_unfiltered, N = 0;
    sum_xy, sum_x2, sum_x, sum_y, m_slope, b_intercept = 0;
}

int main (int argc, char* argv[]) {
    if (argc < 6) {
        exit(1); // should not happen but just in case
    }

    bjk_clear();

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

int fit_linear_model (double * geno, double* pheno) {
    for (int i = 0; i < N; i++) {
       sum_xy += geno[i] * pheno[i];
       sum_x += geno[i];
       sum_y += pheno[i];
       sum_x2 += geno[i] * geno[i];
    }
    double m_num = (N * sum_xy) - (sum_x * sum_y);
    double m_denom = (N * sum_x2) - (sum_x * sum_x);

    if (!m_denom || !N) {
        return -1; // failure, divide by 0 -> prob have to deal with this in another way in the future
    }

    m_slope = m_num / m_denom;
    b_intercept = (sum_y - (m_slope * sum_x)) / N;
    return 0;
}

void load_raw_geno (char* file_name) {
    FILE* geno_file = fopen(file_name, "rb");
    int fam_size = (fam_size_unfiltered + 31)/ 32;
    intptr_t * buffer = calloc (fam_size, sizeof(uintptr_t)); // 2 bits per geno, round to nearest word size
    while (!load_raw2(num_bytes_SNP_geno, index_last_word, bit_mask, geno_file, buffer)) {
        for (int i = 0; i < fam_size_unfiltered; i++) {
            double *genotypes = malloc(fam_size_unfiltered * sizeof(double));
            switch(EXTRACT_2BIT_GENO(buffer, i)) {
                case 0:
                    genotypes[i] = 0.0;
                    break;
                case 2:
                    genotypes[i] = 1.0;
                    break;
                case 3:
                    genotypes[i] = 2.0;
                    break;
                default: 
                    genotypes[i] = -1.0;
                    break;                
            }
        }
    }
}

void load_raw_pheno (char* file_name) { //.fam file
    FILE* pheno_file = fopen(file_name, "rb");
    char* line;
    size_t len;
    char* delims = "%[^_]_%[^_]_%[^_]_%[^_]_%[^_]_";
    double* pheno_buffer = malloc(sizeof(double) * fam_size_unfiltered);

    int index = 0;
    while (getline(&line, &len, pheno_file) != -1) {
        char* fid;
        char* wfid; // within-family
        char* wfidd; // within-family dad
        char* wfidm; //within-family mom
        int sex_code;
        int pheno_val;
        sscanf(line, delims, fid, wfid, wfidd, wfidm, sex_code, pheno_val); // extract .fam cols
        pheno_buffer[index] = pheno_val;
        index++;
    }
}

void clean_values (double* geno, double* pheno) {
    N = 0; 
    for (int i = 0; i < fam_size_unfiltered; i++) {
        if (geno[i] != -1 && pheno[i] != 0 && pheno[i] != -9) { // also have to check NaN for pheno in future
            clean_geno[N] = geno[i];
            clean_pheno[N] = pheno[i];
            N++;
        }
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