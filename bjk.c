#include <pthread.h>
#include <stdio.h>
#include "plink_common.h"
#include <stdio.h>
#include <stdbool.h>
#include "bjk.h"


// vals from plink 1.9
uintptr_t num_bytes_SNP_geno;
uintptr_t index_last_word;
uintptr_t bit_mask;
int fam_size_unfiltered;
int N;

int bjk_m; // num of replicates
int bjk_d; // num of removed
bool blkjck;
bool cluster;
char* covariates;
char* bfile_name;

void bjk_clear() {
    num_bytes_SNP_geno, index_last_word, bit_mask = 0;
    fam_size_unfiltered, N = 0;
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

   exit(0);
}

int bjk_calculate(double* geno, double* pheno) {

    int* bjk_replicates = malloc(sizeof(int) * bjk_m);
    pthread_t threads[bjk_m];
    int i = 0;

    while (i < bjk_m) {

        int begin = i;
        for (; i < NUM_THREADS + begin; i++) {
            struct replicates_args *args = malloc(sizeof(struct replicates_args));
            args->geno = geno;
            args->pheno = pheno;
            args->replicates = bjk_replicates;
            args->index = i;
            pthread_create(threads[i], NULL, bjk_replicate, args);
        }
        i = begin;
        for (; i < NUM_THREADS + begin; i++) {
            int exit_status;
            pthread_join(threads[i], &exit_status);
        }
    }

    exit(0);
}

int bjk_replicate (struct replicates_args *args) {
    // bjk_remove_indices <- sample.int(sample_size, bjk_d)
    int remove_indices[bjk_d];
    unsigned int seed;
    for (int i = 0; i < bjk_d; i++) {
        remove_indices[i] = rand_r(&seed) / (RAND_MAX / N + 1);
    }
    // fit_m <- glm(trait[-bjk_remove_indices] ~ snp_geno[-bjk_remove_indices], family = binomial) // refit the data without the removed d indices
    // beta_hat_m <- coef(fit_m)[2]
    // bjk_replicates[l] <- beta_hat_m
}

struct lin_reg* fit_linear_model (double * geno, double* pheno) {
    double sum_xy;
    int sum_x2;
    int sum_x;
    double sum_y;
    for (int i = 0; i < N; i++) {
       sum_xy += geno[i] * pheno[i];
       sum_x += geno[i];
       sum_y += pheno[i];
       sum_x2 += geno[i] * geno[i];
    }
    double m_num = (N * sum_xy) - (sum_x * sum_y);
    double m_denom = (N * sum_x2) - (sum_x * sum_x);

    if (!m_denom || !N) {
        return NULL; // failure, divide by 0 -> prob have to deal with this in another way in the future
    }

    struct lin_reg *lin_results = malloc(sizeof (struct lin_reg));
    lin_results->m_slope = m_num / m_denom;
    lin_results->b_intercept = (sum_y - (lin_results->m_slope * sum_x)) / N;
    return lin_results;
}

void run_snps (char* file_name) {
    FILE* geno_file = fopen(file_name, "rb");
    int fam_size = (fam_size_unfiltered + 31)/ 32;
    intptr_t * buffer = calloc (fam_size, sizeof(uintptr_t)); // 2 bits per geno, round to nearest word size
    read_fam (file_name);
    double* raw_phenotypes = load_raw_pheno(file_name);
    while (!load_raw2(num_bytes_SNP_geno, index_last_word, bit_mask, geno_file, buffer)) {
        double* raw_genotypes = load_raw_geno(buffer);
        struct clean_geno_pheno* clean_vals = clean_values(raw_genotypes, raw_phenotypes);
        struct lin_reg* linear_model = fit_linear_model(clean_vals->geno, clean_vals->pheno);
        if(linear_model){
            
            if (blkjck) { // do bjk SE calculation
                bjk_calculate(clean_vals->geno, clean_vals->pheno);
            }

            if (cluster) { // do cluster

            }

        } else {
            // throw error in future
            return;
        }
    }
}

double* load_raw_geno (intptr_t* buffer) {
    double *genotypes = malloc(fam_size_unfiltered * sizeof(double));
    for (int i = 0; i < fam_size_unfiltered; i++) {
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
    return genotypes;
}

double* load_raw_pheno (char* file_name) { //.fam file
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
    return pheno_buffer;
}

struct clean_geno_pheno* clean_values (double* geno, double* pheno) {
    N = 0;
    struct clean_geno_pheno *clean_vals = malloc(sizeof(struct clean_geno_pheno));
    for (int i = 0; i < fam_size_unfiltered; i++) {
        if (geno[i] != -1 && pheno[i] != 0 && pheno[i] != -9) { // also have to check NaN for pheno in future
            clean_vals->geno[N] = geno[i];
            clean_vals->pheno[N] = pheno[i];
            N++;
        }
    }
    return clean_vals;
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