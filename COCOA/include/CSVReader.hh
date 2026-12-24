#ifndef __CSVREADER_H__
#define __CSVREADER_H__

#include <cmath>
#include <string>
#include <vector>
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
// #include "DataStorage.hh"

class CSVReader
{
    public:
        CSVReader();
        // Values outside [min_value, max_value] are rejected.
        void read_record(TH1F &hist, std::string filename, double min_value = -HUGE_VAL,
                         double max_value = HUGE_VAL);
        void read_record(TH3F &hist, std::string filename, double min_value = -HUGE_VAL,
                         double max_value = HUGE_VAL);
        void FillTrackingConfig() ;
        // The tracking and PFlow tables read at the start of a run, relative
        // to the working directory. COCOAMain checks them as inputs, so that
        // no output of the job can replace them (issue #267).
        static const std::vector<std::string> &TablePaths();
        // The tables as read: path as in TablePaths(), resolved path, MD5 of the
        // content and the content itself (RunInfo.calibration_*, issue #102).
        struct Table
        {
            std::string path, resolved_path, md5, text;
        };
        const std::vector<Table> &Tables() const { return m_tables; }
        // MD5 over the path and the MD5 of every table: the same for the same
        // tables in any working directory.
        std::string TablesMD5() const;
        static CSVReader &GetInstance() 
        {
            static CSVReader csv; 
            return csv; 
        };
		TH1F hits_sigma_A0; 
		TH1F hits_sigma_Z0; 
		TH1F hits_sigma_QP; 
		TH1F hits_sigma_Theta; 
		TH1F hits_sigma_Phi; 
		TH1F hist_recon_eff;
		TH3F hist_pflow_mean_template;
		TH3F hist_pflow_std_template;

    private:
        // Reads a file and adds it to Tables().
        const Table &Load(const std::string &filename);
        std::vector<Table> m_tables;
};

#endif // __CSVREADER_H__
