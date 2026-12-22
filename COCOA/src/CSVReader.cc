#include "CSVReader.hh"

#include <stdexcept>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include "G4ios.hh"

#include <cmath>
#include <vector>

namespace
{
// Reads the data rows of a calibration table (the first line is a header and
// is skipped) and rejects what used to give an invalid histogram while the run
// still succeeded (issue #182): a missing, unreadable, empty or header-only
// file, a row with the wrong number of columns, and a field that is not a
// finite number. Blank lines are ignored. Errors name the file and line and
// are reported by main() as "COCOA: fatal error", exit status 1, before any
// event.
std::string Number(double value)
{
    std::ostringstream text;
    text << value;
    return text.str();
}

std::vector<std::vector<double>> ReadTable(const std::string &filename, std::size_t columns)
{
    std::ifstream fin(filename);
    if (!fin)
        throw std::runtime_error("cannot open " + filename +
                                 " (COCOA reads it relative to the working directory; run from the build directory)");
    auto fail = [&](long line, const std::string &reason) {
        throw std::runtime_error("invalid calibration table " + filename +
                                 (line > 0 ? " line " + std::to_string(line) : std::string()) + ": " + reason);
    };
    std::vector<std::vector<double>> rows;
    std::string line;
    long number = 0;
    for (; std::getline(fin, line); ++number)
    {
        if (number == 0)
            continue; // header
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos)
            continue;
        std::vector<double> row;
        std::stringstream fields(line);
        for (std::string word; std::getline(fields, word, ',');)
        {
            std::size_t used = 0;
            double value = 0.;
            try { value = std::stod(word, &used); }
            catch (const std::exception &) { used = 0; }
            if (used == 0 || word.find_first_not_of(" \t", used) != std::string::npos || !std::isfinite(value))
                fail(number + 1, "'" + word + "' is not a finite number");
            row.push_back(value);
        }
        if (row.size() != columns)
            fail(number + 1, "expected " + std::to_string(columns) + " columns, found " +
                                 std::to_string(row.size()));
        rows.push_back(row);
    }
    if (fin.bad())
        fail(0, "read error");
    if (rows.empty())
        fail(0, number == 0 ? "the file is empty" : "the file has no data rows");
    return rows;
}
} // namespace

CSVReader::CSVReader()
{
    FillTrackingConfig();
}

void CSVReader::read_record(TH1F &hist, std::string filename, double min_value, double max_value)
{
    // Rows: lower bin edge, value. The last bin extends to 1e11.
    const std::vector<std::vector<double>> value = ReadTable(filename, 2);
    const int nbins = value.size();
    std::vector<Double_t> xEdges(nbins + 1);
    for (int i = 0; i < nbins; i++)
    {
        xEdges[i] = value[i][0];
        if (i > 0 && !(xEdges[i] > xEdges[i - 1]))
            throw std::runtime_error("invalid calibration table " + filename + ": bin edges must increase (" +
                                     Number(xEdges[i - 1]) + " then " + Number(xEdges[i]) + ")");
        if (value[i][1] < min_value || value[i][1] > max_value)
            throw std::runtime_error("invalid calibration table " + filename + ": value " + Number(value[i][1]) +
                                     " at edge " + Number(xEdges[i]) + " must be " +
                                     (std::isinf(max_value) ? ">= " + Number(min_value)
                                                            : "in [" + Number(min_value) + ", " + Number(max_value) + "]"));
    }
    xEdges[nbins] = 100000000000; //inf
    if (!(xEdges[nbins] > xEdges[nbins - 1]))
        throw std::runtime_error("invalid calibration table " + filename + ": last bin edge must be below 1e11");
    hist = TH1F(filename.c_str(), "h1", nbins, xEdges.data());
    for (int i = 1; i <= nbins; i++)
        hist.SetBinContent(i, value[i - 1][1]);
}

void CSVReader::read_record(TH3F &hist, std::string filename)
{
    // Rows: x, y, z, value. (Like the TH1 tables, the first line is skipped;
    // see issue #32 for the template files.)
    const std::vector<std::vector<double>> value = ReadTable(filename, 4);
    int nbins = value.size();

    int num_x_bins = 1;
    int num_y_bins = 1;
    int num_z_bins = 1;
    float buff_x = value.at(0).at(0);
    float buff_y = value.at(0).at(1);
    float buff_z = value.at(0).at(2);
    for (int i = 0; i < nbins; i++)
    {
        if (buff_x < value.at(i).at(0))
            num_x_bins++;
        else if (buff_x > value.at(i).at(0))
            num_x_bins = 1;
        if (buff_y < value.at(i).at(1))
            num_y_bins++;
        else if (buff_y > value.at(i).at(1))
            num_y_bins = 1;
        if (buff_z < value.at(i).at(2))
            num_z_bins++;
        else if (buff_z > value.at(i).at(2))
            num_z_bins = 1;
        buff_x = value.at(i).at(0);
        buff_y = value.at(i).at(1);
        buff_z = value.at(i).at(2);
    }
    Double_t *xEdges = new Double_t[num_x_bins + 1];
    Double_t *yEdges = new Double_t[num_y_bins + 1];
    Double_t *zEdges = new Double_t[num_z_bins + 1];
    int i_x = 0;
    int i_y = 0;
    int i_z = 0;
    xEdges[0] = value.at(0).at(0);
    yEdges[0] = value.at(0).at(1);
    zEdges[0] = value.at(0).at(2);
    for (int i = 0; i < nbins; i++)
    {
        if (xEdges[i_x] < value.at(i).at(0))
            i_x++;
        else if (xEdges[i_x] > value.at(i).at(0))
            i_x = 0;
        if (yEdges[i_y] < value.at(i).at(1))
            i_y++;
        else if (yEdges[i_y] > value.at(i).at(1))
            i_y = 0;
        if (zEdges[i_z] < value.at(i).at(2))
            i_z++;
        else if (zEdges[i_z] > value.at(i).at(2))
            i_z = 0;
        xEdges[i_x] = value.at(i).at(0);
        yEdges[i_y] = value.at(i).at(1);
        zEdges[i_z] = value.at(i).at(2);
    }
    xEdges[num_x_bins] = 100000000000;
    yEdges[num_y_bins] = 100000000000;
    zEdges[num_z_bins] = 100000000000;

    const char *char_name = filename.c_str();
    hist = TH3F(char_name, "h3", num_x_bins, xEdges, num_y_bins, yEdges, num_z_bins, zEdges);
    buff_x = value.at(0).at(0);
    buff_y = value.at(0).at(1);
    buff_z = value.at(0).at(2);
    num_x_bins = 1;
    num_y_bins = 1;
    num_z_bins = 1;
    for (int i = 1; i <= nbins; i++)
    {
        if (buff_x < value.at(i - 1).at(0))
            num_x_bins++;
        else if (buff_x > value.at(i - 1).at(0))
            num_x_bins = 1;
        buff_x = value.at(i - 1).at(0);
        if (buff_y < value.at(i - 1).at(1))
            num_y_bins++;
        else if (buff_y > value.at(i - 1).at(1))
            num_y_bins = 1;
        if (buff_z < value.at(i - 1).at(2))
            num_z_bins++;
        else if (buff_z > value.at(i - 1).at(2))
            num_z_bins = 1;
        buff_x = value.at(i - 1).at(0);
        buff_y = value.at(i - 1).at(1);
        buff_z = value.at(i - 1).at(2);
        hist.SetBinContent(num_x_bins, num_y_bins, num_z_bins, value.at(i - 1).at(3));
    }
    delete[] xEdges;
    delete[] yEdges;
    delete[] zEdges;
}

const std::vector<std::string> &CSVReader::TablePaths()
{
    static const std::vector<std::string> paths = {
        "./tracking_configuration/d0_resolution.csv",
        "./tracking_configuration/z0_resolution.csv",
        "./tracking_configuration/qp_resolution.csv",
        "./tracking_configuration/theta_resolution.csv",
        "./tracking_configuration/phi_resolution.csv",
        "./tracking_configuration/reconstruction_efficiency.csv",
        "./pflow_configuration/pflow_mean_template.csv",
        "./pflow_configuration/pflow_std_template.csv",
    };
    return paths;
}

void CSVReader::FillTrackingConfig()
{
    // In the order of TablePaths(). Resolutions are non-negative widths, the
    // efficiency a probability.
    const std::vector<std::string> &path = TablePaths();
    read_record(hits_sigma_A0, path[0], 0.);
    read_record(hits_sigma_Z0, path[1], 0.);
    read_record(hits_sigma_QP, path[2], 0.);
    read_record(hits_sigma_Theta, path[3], 0.);
    read_record(hits_sigma_Phi, path[4], 0.);
    read_record(hist_recon_eff, path[5], 0., 1.);
    read_record(hist_pflow_mean_template, path[6]);
    read_record(hist_pflow_std_template, path[7]);
}
