#include "CSVReader.hh"

#include <stdexcept>
#include <string>
#include <fstream>
#include <sstream>

#include "TMD5.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <iterator>
#include <map>
#include <set>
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
// line is a header if it has no number. With need_header it must be one; without,
// it can also be the first data row, which was always skipped before (issue #32).
// Blank lines are ignored, also before the header. Errors name the file and line and are reported by
// main() as "COCOA: fatal error", exit status 1, before any event.
[[noreturn]] void Fail(const std::string &filename, long line, const std::string &reason)
{
    throw std::runtime_error("invalid calibration table " + filename +
                             (line > 0 ? " line " + std::to_string(line) : std::string()) + ": " + reason);
}

struct Row
{
    long line;
    std::vector<double> value;
};

std::vector<Row> ReadTable(const std::string &filename, const std::string &text, std::size_t columns, bool need_header)
{
    auto fail = [&](long line, const std::string &reason) { Fail(filename, line, reason); };
    const std::string expected = "expected " + std::to_string(columns) + " columns, found ";
    std::vector<Row> rows;
    std::istringstream input(text);
    std::string line;
    long number = 0;
    bool started = false;
    while (std::getline(input, line))
    {
        ++number;
        if (number == 1 && line.compare(0, 3, "\xEF\xBB\xBF") == 0)
            line.erase(0, 3); // UTF-8 byte-order mark
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos)
            continue;
        const std::vector<std::string> fields = Fields(line);
        const bool first = !started; // the first line that is not blank
        started = true;
        if (first)
        {
            std::string numeric;
            double value = 0.;
            for (const std::string &field : fields)
                if (numeric.empty() && ParseNumber(field, value))
                    numeric = field;
            if (!numeric.empty() && need_header)
                fail(number, "'" + numeric + "' is a number, but the first line must be a header with column names "
                        "(it is not read as data)");
            if (numeric.empty())
            {
                if (fields.size() != columns)
                    fail(number, "the header must name " + std::to_string(columns) + " columns, found " +
                                     std::to_string(fields.size()));
                continue;
            }
        }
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
        rows.push_back({number, row});
    }
    if (rows.empty())
        fail(0, number == 0 ? "the file is empty" : "the file has no data rows");
    return rows;
}

// The last column is the value, the others are bin edges.
void CheckRange(const std::string &filename, const Row &row, double min_value, double max_value)
{
    const double value = row.value.back();
    if (value >= min_value && value <= max_value)
        return;
    std::string edges;
    for (std::size_t i = 0; i + 1 < row.value.size(); ++i)
        edges += (i ? ", " : "") + Number(row.value[i]);
    Fail(filename, row.line, "value " + Number(value) + " at edge " + edges + " must be " +
                                 (std::isinf(max_value) ? ">= " + Number(min_value)
                                                        : "in [" + Number(min_value) + ", " + Number(max_value) + "]"));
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
    const std::vector<Row> rows = ReadTable(filename, Load(filename).text, 2, true);
    const int nbins = rows.size();
    std::vector<Double_t> xEdges(nbins + 1);
    for (int i = 0; i < nbins; i++)
    {
        xEdges[i] = rows[i].value[0];
        if (i > 0 && !(xEdges[i] > xEdges[i - 1]))
            Fail(filename, rows[i].line, "bin edges must increase (" + Number(xEdges[i - 1]) + " then " + Number(xEdges[i]) + ")");
        CheckRange(filename, rows[i], min_value, max_value);
    }
    xEdges[nbins] = kLastEdge;
    hist = TH1F(filename.c_str(), "h1", nbins, xEdges.data());
    for (int i = 1; i <= nbins; i++)
        hist.SetBinContent(i, rows[i - 1].value[1]);
}

void CSVReader::read_record(TH3F &hist, std::string filename, double min_value, double max_value)
{
    // Rows: lower bin edges in x, y and z, value; one row for every combination
    // of the edges, in any order. The last bin of each axis extends to 1e11.
    const std::vector<Row> rows = ReadTable(filename, Load(filename).text, 4, false);
    std::map<std::array<double, 3>, long> lines;
    std::set<double> axes[3];
    for (const Row &row : rows)
    {
        CheckRange(filename, row, min_value, max_value);
        const auto inserted = lines.insert({{row.value[0], row.value[1], row.value[2]}, row.line});
        if (!inserted.second)
            Fail(filename, row.line, "the same bin edges as line " + std::to_string(inserted.first->second));
        for (int i = 0; i < 3; ++i)
            axes[i].insert(row.value[i]);
    }
    std::vector<double> edges[3];
    for (int i = 0; i < 3; ++i)
    {
        // Below the first edge the histogram would give 0 without a message.
        if (*axes[i].begin() > 0.)
            Fail(filename, 0, "the lowest bin edge in column " + std::to_string(i + 1) + " is " + Number(*axes[i].begin()) +
                                  ", but the table must start at 0");
        edges[i].assign(axes[i].begin(), axes[i].end());
        edges[i].push_back(kLastEdge);
    }
    for (const double x : axes[0])
        for (const double y : axes[1])
            for (const double z : axes[2])
                if (!lines.count({x, y, z}))
                    Fail(filename, 0, "no row for the bin edges " + Number(x) + ", " + Number(y) + ", " + Number(z));

    hist = TH3F(filename.c_str(), "h3", axes[0].size(), edges[0].data(), axes[1].size(), edges[1].data(),
                axes[2].size(), edges[2].data());
    const auto bin = [&](int axis, double edge) {
        return static_cast<int>(std::distance(axes[axis].begin(), axes[axis].find(edge))) + 1;
    };
    for (const Row &row : rows)
        hist.SetBinContent(bin(0, row.value[0]), bin(1, row.value[1]), bin(2, row.value[2]), row.value[3]);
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
    // efficiency a probability. The PFlow templates are the mean and width of E/p
    // in bins of pT (MeV), |eta| and the layer of highest energy density.
    const std::vector<std::string> &path = TablePaths();
    m_tables.clear();
    read_record(hits_sigma_A0, path[0], 0.);
    read_record(hits_sigma_Z0, path[1], 0.);
    read_record(hits_sigma_QP, path[2], 0.);
    read_record(hits_sigma_Theta, path[3], 0.);
    read_record(hits_sigma_Phi, path[4], 0.);
    read_record(hist_recon_eff, path[5], 0., 1.);
    read_record(hist_pflow_mean_template, path[6], 0.);
    read_record(hist_pflow_std_template, path[7], 0.);
}
