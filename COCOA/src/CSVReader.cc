#include "CSVReader.hh"

#include <stdexcept>
#include <string>
#include <fstream>
#include <sstream>

#include "TMD5.h"

#include <cmath>
#include <filesystem>
#include <system_error>
#include <vector>

namespace
{
// Upper edge of the last bin of every axis.
constexpr double kLastEdge = 100000000000;

std::string Number(double value)
{
    std::ostringstream text;
    text << value;
    return text.str();
}

// All comma-separated fields of a line, also an empty one after a trailing
// comma (std::getline drops that one, issue #270).
std::vector<std::string> Fields(const std::string &line)
{
    std::vector<std::string> fields;
    std::size_t begin = 0;
    for (std::size_t comma; (comma = line.find(',', begin)) != std::string::npos; begin = comma + 1)
        fields.push_back(line.substr(begin, comma - begin));
    fields.push_back(line.substr(begin));
    return fields;
}

// The field is one number, with blanks around it at most.
bool ParseNumber(const std::string &field, double &value)
{
    std::size_t used = 0;
    try { value = std::stod(field, &used); }
    catch (const std::exception &) { return false; }
    return field.find_first_not_of(" \t", used) == std::string::npos;
}

// Reads the data rows of a calibration table and rejects what used to give an
// invalid histogram while the run still succeeded (issues #182, #270): an empty
// or header-only file, a row with the wrong number of columns, a field that is
// not a finite number, and a value that a float histogram cannot hold. The first
// line is a header and is skipped. With check_header it must be one: a table
// without a header would lose its first bin. Blank lines are ignored. Errors name
// the file and line and are reported by main() as "COCOA: fatal error", exit
// status 1, before any event.
std::vector<std::vector<double>> ReadTable(const std::string &filename, const std::string &text, std::size_t columns,
                                           bool check_header)
{
    auto fail = [&](long line, const std::string &reason) {
        throw std::runtime_error("invalid calibration table " + filename +
                                 (line > 0 ? " line " + std::to_string(line) : std::string()) + ": " + reason);
    };
    const std::string expected = "expected " + std::to_string(columns) + " columns, found ";
    std::vector<std::vector<double>> rows;
    std::istringstream input(text);
    std::string line;
    long number = 0;
    while (std::getline(input, line))
    {
        ++number;
        if (number == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0)
            line.erase(0, 3); // UTF-8 byte-order mark
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        const std::vector<std::string> fields = Fields(line);
        if (number == 1)
        {
            if (!check_header)
                continue;
            double value = 0.;
            for (const std::string &field : fields)
                if (ParseNumber(field, value))
                    fail(1, "'" + field + "' is a number, but the first line must be a header with column names "
                            "(it is not read as data)");
            if (fields.size() != columns)
                fail(1, "the header must name " + std::to_string(columns) + " columns, found " +
                            std::to_string(fields.size()));
            continue;
        }
        if (line.find_first_not_of(" \t") == std::string::npos)
            continue;
        if (fields.size() != columns)
            fail(number, expected + std::to_string(fields.size()));
        std::vector<double> row;
        for (const std::string &field : fields)
        {
            double value = 0.;
            if (!ParseNumber(field, value) || !std::isfinite(value))
                fail(number, "'" + field + "' is not a finite number");
            row.push_back(value);
        }
        // The bin contents are float; the edges are double and end at kLastEdge.
        const float content = static_cast<float>(row.back());
        if (std::isinf(content) || (content == 0.f && row.back() != 0.))
            fail(number, "value " + fields.back() + " is outside the range of a float");
        for (std::size_t i = 0; i + 1 < columns; ++i)
            if (!(row[i] < kLastEdge))
                fail(number, "bin edge " + fields[i] + " must be below 1e11");
        rows.push_back(row);
    }
    if (rows.empty())
        fail(0, number == 0 ? "the file is empty" : "the file has no data rows");
    return rows;
}
} // namespace

CSVReader::CSVReader()
{
    FillTrackingConfig();
}

const CSVReader::Table &CSVReader::Load(const std::string &filename)
{
    std::ifstream fin(filename, std::ios::binary);
    if (!fin)
        throw std::runtime_error("cannot open " + filename +
                                 " (COCOA reads it relative to the working directory; run from the build directory)");
    // The recorded text is the one that is parsed, also if the file changes later.
    Table table;
    table.path = filename;
    char buffer[65536];
    while (fin.read(buffer, sizeof(buffer)) || fin.gcount() > 0)
        table.text.append(buffer, fin.gcount());
    if (fin.bad())
        throw std::runtime_error("invalid calibration table " + filename + ": read error");
    std::error_code error;
    table.resolved_path = std::filesystem::canonical(filename, error).string();
    if (error)
        table.resolved_path = std::filesystem::absolute(filename).string();
    TMD5 md5;
    md5.Update(reinterpret_cast<const UChar_t *>(table.text.data()), table.text.size());
    md5.Final();
    table.md5 = md5.AsString();
    m_tables.push_back(table);
    return m_tables.back();
}

std::string CSVReader::TablesMD5() const
{
    TMD5 md5;
    for (const Table &table : m_tables)
    {
        const std::string record = table.path + "=" + table.md5 + "\n";
        md5.Update(reinterpret_cast<const UChar_t *>(record.data()), record.size());
    }
    md5.Final();
    return md5.AsString();
}

void CSVReader::read_record(TH1F &hist, std::string filename, double min_value, double max_value)
{
    // Rows: lower bin edge, value. The last bin extends to 1e11.
    const std::vector<std::vector<double>> value = ReadTable(filename, Load(filename).text, 2, true);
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
    xEdges[nbins] = kLastEdge;
    hist = TH1F(filename.c_str(), "h1", nbins, xEdges.data());
    for (int i = 1; i <= nbins; i++)
        hist.SetBinContent(i, value[i - 1][1]);
}

void CSVReader::read_record(TH3F &hist, std::string filename)
{
    // Rows: x, y, z, value. The first line is skipped without a check: the
    // shipped template files have no header and lose their first row (issue #32).
    const std::vector<std::vector<double>> value = ReadTable(filename, Load(filename).text, 4, false);
    int nbins = value.size();

    int num_x_bins = 1;
    int num_y_bins = 1;
    int num_z_bins = 1;
    double buff_x = value.at(0).at(0);
    double buff_y = value.at(0).at(1);
    double buff_z = value.at(0).at(2);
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
    xEdges[num_x_bins] = kLastEdge;
    yEdges[num_y_bins] = kLastEdge;
    zEdges[num_z_bins] = kLastEdge;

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
    m_tables.clear();
    read_record(hits_sigma_A0, path[0], 0.);
    read_record(hits_sigma_Z0, path[1], 0.);
    read_record(hits_sigma_QP, path[2], 0.);
    read_record(hits_sigma_Theta, path[3], 0.);
    read_record(hits_sigma_Phi, path[4], 0.);
    read_record(hist_recon_eff, path[5], 0., 1.);
    read_record(hist_pflow_mean_template, path[6]);
    read_record(hist_pflow_std_template, path[7]);
}
