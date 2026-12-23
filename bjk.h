// defined as a macro since type of idx can vary; might want a debug
// compilation mode which performs type-checking, though
#define EXTRACT_2BIT_GENO(ulptr, idx) (((ulptr)[(idx) / BITCT2] >> (2 * ((idx) % BITCT2))) & 3) // Macro from plink 1.9
#define NUM_THREADS 8

struct clean_geno_pheno {
    double* geno;
    double* pheno;
};

struct lin_reg {
    int m_slope;
    int b_intercept;
};

struct replicates_args {
    double* geno;
    double* pheno;
    int* replicates;
    int index;
};

void bjk_clear();

int main (int argc, char* argv[]);

int bjk_calculate(double* geno, double* pheno);

int bjk_replicate (struct replicates_args *args);

struct lin_reg* fit_linear_model (double * geno, double* pheno);

void run_snps (char* file_name);

double* load_raw_geno (intptr_t* buffer);

double* load_raw_pheno (char* file_name);

struct clean_geno_pheno* clean_values (double* geno, double* pheno);

int read_fam (char* file_name);