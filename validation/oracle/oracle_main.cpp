// Reference program: GCTA's own COJO code (main/joint_meta.cpp and the data functions of
// main/data.cpp, compiled unchanged) behind a small driver that follows the order of calls of
// GCTA's main/option.cpp. Its only additions are --precision N (significant digits written to
// the output files, GCTA writes 6) and, with COJO_ORACLE_TRACE set, one line on stderr per
// selection step. It exists to check cojo_fast against GCTA's arithmetic to the last bit.
#include <cstdlib>
#include <cstring>
#include "gcta.h"

int main(int argc, char *argv[])
{
    string bfile, kp_indi_file, rm_indi_file, extract_snp_file, exclude_snp_file, out = "gcta";
    int extract_chr_start = 0, extract_chr_end = 0, autosome_num = 22;
    double maf = 0.0, max_maf = 0.0;
    string massoc_file, massoc_cond_snplist;
    int massoc_wind = 1e7, massoc_top_SNPs = -1, massoc_mld_slct_alg = 0;
    double massoc_p = 5e-8, massoc_collinear = 0.9, massoc_gc_val = -1;
    bool massoc_slct_flag = false, massoc_joint_flag = false, massoc_gc_flag = false, massoc_actual_geno_flag = false;
    double massoc_out_pC_thresh = -1, freq_thresh = 0.2;
    int precision = 6;

    vector<char *> av(argc + 2);
    for (int i = 0; i < argc; i++) av[i] = argv[i];
    av[argc] = const_cast<char *>("gcta");
    av[argc + 1] = const_cast<char *>("gcta");
    for (int i = 1; i < argc; i++) {
        if (strcmp(av[i], "--bfile") == 0) bfile = av[++i];
        else if (strcmp(av[i], "--keep") == 0) kp_indi_file = av[++i];
        else if (strcmp(av[i], "--remove") == 0) rm_indi_file = av[++i];
        else if (strcmp(av[i], "--extract") == 0) extract_snp_file = av[++i];
        else if (strcmp(av[i], "--exclude") == 0) exclude_snp_file = av[++i];
        else if (strcmp(av[i], "--chr") == 0) extract_chr_start = extract_chr_end = atoi(av[++i]);
        else if (strcmp(av[i], "--maf") == 0) maf = atof(av[++i]);
        else if (strcmp(av[i], "--max-maf") == 0) max_maf = atof(av[++i]);
        else if (strcmp(av[i], "--out") == 0) out = av[++i];
        else if (strcmp(av[i], "--thread-num") == 0 || strcmp(av[i], "--threads") == 0) ++i;
        else if (strcmp(av[i], "--cojo-file") == 0) massoc_file = av[++i];
        else if (strcmp(av[i], "--cojo-slct") == 0 || strcmp(av[i], "--cojo-stepwise") == 0) { massoc_slct_flag = true; massoc_mld_slct_alg = 0; }
        else if (strcmp(av[i], "--cojo-forward") == 0) { massoc_slct_flag = true; massoc_mld_slct_alg = 1; }
        else if (strcmp(av[i], "--cojo-backward") == 0) { massoc_slct_flag = true; massoc_mld_slct_alg = 2; }
        else if (strcmp(av[i], "--cojo-top-SNPs") == 0) { massoc_slct_flag = true; massoc_top_SNPs = atoi(av[++i]); }
        else if (strcmp(av[i], "--cojo-actual-geno") == 0) massoc_actual_geno_flag = false;
        else if (strcmp(av[i], "--cojo-p") == 0) massoc_p = atof(av[++i]);
        else if (strcmp(av[i], "--restrict-output-pC") == 0) massoc_out_pC_thresh = strtod(av[++i], NULL);
        else if (strcmp(av[i], "--cojo-collinear") == 0) massoc_collinear = atof(av[++i]);
        else if (strcmp(av[i], "--cojo-wind") == 0) { massoc_wind = atoi(av[++i]); massoc_wind *= 1000; }
        else if (strcmp(av[i], "--cojo-joint") == 0) massoc_joint_flag = true;
        else if (strcmp(av[i], "--cojo-cond") == 0) massoc_cond_snplist = av[++i];
        else if (strcmp(av[i], "--cojo-gc") == 0) {
            massoc_gc_flag = true;
            i++;
            if (strcmp(av[i], "gcta") == 0 || strncmp(av[i], "--", 2) == 0) { massoc_gc_val = -1; i--; }
            else massoc_gc_val = atof(av[i]);
        }
        else if (strcmp(av[i], "--diff-freq") == 0) freq_thresh = atof(av[++i]);
        else if (strcmp(av[i], "--precision") == 0) precision = atoi(av[++i]);
        else { cerr << "oracle: unknown option " << av[i] << endl; return 2; }
    }

    gcta *pter_gcta = new gcta(autosome_num, -1.0, out);
    pter_gcta->_oracle_precision = precision;
    pter_gcta->set_diff_freq(freq_thresh);
    pter_gcta->read_famfile(bfile + ".fam");
    if (!kp_indi_file.empty()) pter_gcta->keep_indi(kp_indi_file);
    if (!rm_indi_file.empty()) pter_gcta->remove_indi(rm_indi_file);
    pter_gcta->read_bimfile(bfile + ".bim");
    if (!extract_snp_file.empty()) pter_gcta->extract_snp(extract_snp_file);
    if (extract_chr_start > 0) pter_gcta->extract_chr(extract_chr_start, extract_chr_end);
    if (!exclude_snp_file.empty()) pter_gcta->exclude_snp(exclude_snp_file);
    pter_gcta->read_bedfile(bfile + ".bed");
    if (maf > 0) pter_gcta->filter_snp_maf(maf);
    if (max_maf > 0.0) pter_gcta->filter_snp_max_maf(max_maf);
    if (massoc_slct_flag | massoc_joint_flag) {
        pter_gcta->set_massoc_pC_thresh(massoc_out_pC_thresh);
        pter_gcta->run_massoc_slct(massoc_file, massoc_wind, massoc_p, massoc_collinear, massoc_top_SNPs, massoc_joint_flag, massoc_gc_flag, massoc_gc_val, massoc_actual_geno_flag, massoc_mld_slct_alg);
    } else if (!massoc_cond_snplist.empty()) {
        pter_gcta->set_massoc_pC_thresh(massoc_out_pC_thresh);
        pter_gcta->run_massoc_cond(massoc_file, massoc_cond_snplist, massoc_wind, massoc_collinear, massoc_gc_flag, massoc_gc_val, massoc_actual_geno_flag);
    }
    return 0;
}
