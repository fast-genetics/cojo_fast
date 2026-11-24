// Minimal stand-in for GCTA's main/gcta.h, used only to compile GCTA's own COJO source
// (main/joint_meta.cpp and the data functions it needs from main/data.cpp) into a small
// reference program. Types, member names and member types are copied from GCTA's header;
// everything unrelated to COJO is left out. MKL is not included: the COJO code path uses
// Eigen's sparse module and dense vector reductions only, none of which call BLAS.
#ifndef _GCTA_H
#define _GCTA_H

#ifndef EIGEN_YES_I_KNOW_SPARSE_MODULE_IS_NOT_STABLE_YET
#define EIGEN_YES_I_KNOW_SPARSE_MODULE_IS_NOT_STABLE_YET
#endif

#include <cstdio>
#include <cstdint>
#include <cstring>
#include "CommFunc.h"
#include "StrFunc.h"
#include "StatFunc.h"
#include <fstream>
#include <sstream>
#include <iomanip>
#include <bitset>
#include <map>
#include <Eigen/StdVector>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "Logger.h"

typedef Eigen::SparseMatrix<double, Eigen::ColMajor, long long> eigenSparseMat;
EIGEN_DEFINE_STL_VECTOR_SPECIALIZATION(eigenSparseMat);
using namespace Eigen;
using namespace std;

typedef DiagonalMatrix<double, Dynamic, Dynamic> eigenDiagMat;
typedef MatrixXd eigenMatrix;
typedef VectorXd eigenVector;

class gcta {
public:
    gcta(int autosome_num, double rm_ld_cutoff, string out);
    gcta();
    virtual ~gcta();

    void read_famfile(string famfile);
    void read_bimfile(string bimfile);
    void read_bedfile(string bedfile);
    void extract_snp(string snplistfile);
    void exclude_snp(string snplistfile);
    void extract_chr(int chr_start, int chr_end);
    void filter_snp_maf(double maf);
    void filter_snp_max_maf(double max_maf);
    void keep_indi(string indi_list_file);
    void remove_indi(string indi_list_file);

    void set_diff_freq(double freq_diff);
    void run_massoc_slct(string metafile, int wind_size, double p_cutoff, double collinear, int64_t top_SNPs, bool joint_only, bool GC, double GC_val, bool actual_geno, int mld_slct_alg);
    void run_massoc_cond(string metafile, string snplistfile, int wind_size, double collinear, bool GC, double GC_val, bool actual_geno);
    void run_massoc_sblup(string metafile, int wind_size, double lambda);
    void set_massoc_pC_thresh(double thresh);

    int _oracle_precision = 6;   // reference-program addition: digits written to the output files

    void init_keep();
    void init_include();
    void get_rsnp(vector<int> &rsnp);
    void get_rindi(vector<int> &rindi);
    void update_bim(vector<int> &rsnp);
    void update_fam(vector<int> &rindi);
    void update_id_map_kp(const vector<string> &id_list, map<string, int> &id_map, vector<int> &keep);
    void update_id_map_rm(const vector<string> &id_list, map<string, int> &id_map, vector<int> &keep);
    void read_snplist(string snplistfile, vector<string> &snplist, string msg = "SNPs");
    void read_indi_list(string indi_list_file, vector<string> &indi_list);
    void makex_eigenVector(int j, eigenVector &x, bool resize = true, bool minus_2p = false);
    void makex_eigenVector_std(int j, eigenVector &x, bool resize = true, double snp_std = 1.0);
    void calcu_mu(bool ssq_flag = false);
    void mu_func(int j, vector<double> &fac);

    void read_metafile(string metafile, bool GC, double GC_val);
    void init_massoc(string metafile, bool GC, double GC_val);
    void read_fixed_snp(string snplistfile, string msg, vector<int> &pgiven, vector<int> &remain);
    void eigenVector2Vector(eigenVector &x, vector<double> &y);
    void stepwise_slct(vector<int> &slct, vector<int> &remain, eigenVector &bC, eigenVector &bC_se, eigenVector &pC, int mld_slct_alg, uint64_t top_SNPs);
    bool slct_entry(vector<int> &slct, vector<int> &remain, eigenVector &bC, eigenVector &bC_se, eigenVector &pC);
    void slct_stay(vector<int> &slct, eigenVector &bJ, eigenVector &bJ_se, eigenVector &pJ);
    double massoc_calcu_Ve(const vector<int> &slct, eigenVector &bJ, eigenVector &b);
    void massoc_cond(const vector<int> &slct, const vector<int> &remain, eigenVector &bC, eigenVector &bC_se, eigenVector &pC);
    void massoc_joint(const vector<int> &indx, eigenVector &bJ, eigenVector &bJ_se, eigenVector &pJ);
    bool init_B(const vector<int> &indx);
    void init_Z(const vector<int> &indx);
    bool insert_B_and_Z(const vector<int> &indx, int insert_indx);
    void erase_B_and_Z(const vector<int> &indx, int erase_indx);
    void LD_rval(const vector<int> &indx, eigenMatrix &rval);
    bool massoc_sblup(double lambda, eigenVector &bJ);
    void massoc_slct_output(bool joint_only, vector<int> &slct, eigenVector &bJ, eigenVector &bJ_se, eigenVector &pJ, eigenMatrix &rval);
    void massoc_cond_output(vector<int> &remain, eigenVector &bC, eigenVector &bC_se, eigenVector &pC);

    int _autosome_num;
    vector<int> _chr;
    vector<string> _snp_name;
    map<string, int> _snp_name_map;
    vector<double> _genet_dst;
    vector<int> _bp;
    vector<string> _allele1;
    vector<string> _allele2;
    vector<string> _ref_A;
    vector<string> _other_A;
    int _snp_num;
    vector<int> _include;

    vector<string> _fid;
    vector<string> _pid;
    map<string, int> _id_map;
    vector<string> _fa_id;
    vector<string> _mo_id;
    vector<int> _sex;
    vector<double> _pheno;
    int _indi_num;
    vector<int> _keep;

    vector< vector<bool> > _snp_1;
    vector< vector<bool> > _snp_2;

    bool _dosage_flag;
    vector< vector<float> > _geno_dose;
    vector<double> _impRsq;

    vector<double> _mu;
    string _out;

    bool _jma_actual_geno;
    int _jma_wind_size;
    double _jma_p_cutoff;
    double _jma_collinear;
    double _jma_Vp;
    double _jma_Ve;
    double _GC_val;
    int _jma_snpnum_backward;
    int _jma_snpnum_collienar;
    eigenVector _freq;
    eigenVector _beta;
    eigenVector _beta_se;
    eigenVector _chisq;
    eigenVector _pval;
    eigenVector _N_o;
    eigenVector _Nd;
    eigenVector _MSX;
    eigenVector _MSX_B;
    eigenSparseMat _B_N;
    eigenSparseMat _B;
    eigenSparseMat _B_N_i;
    eigenSparseMat _B_i;
    eigenVector _D_N;
    eigenSparseMat _Z_N;
    eigenSparseMat _Z;
    double g_massoc_out_thresh = -1.0;
    double _diff_freq = 0.2;

    // members that only the constructors touch (they belong to other GCTA modules)
    double _rm_ld_cutoff, _y_Ssq, _y2_Ssq, _ncase, _ncase2;
    int _reml_mtd, _reml_inv_mtd, _reml_max_iter, _V_inv_mtd;
    bool _grm_bin_flag, _bivar_reml, _ignore_Ce, _bivar_no_constrain, _flag_CC, _flag_CC2, _within_family,
         _reml_have_bend_A, _reml_force_inv, _reml_AI_not_invertible, _reml_force_converge, _reml_no_converge,
         _reml_fixed_var, _ldscore_adj;
};

#endif
