// Calibration tables as histograms (CSVReader, issue #270). Run from the COCOA
// source directory, which has the shipped tables.
#include "CSVReader.hh"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
int failures = 0;
void require(bool condition, const std::string &message)
{
    if (condition) return;
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
}

std::string folder;
std::string write(const std::string &text)
{
    const std::string path = folder + "/table.csv";
    std::ofstream(path, std::ios::binary) << text;
    return path;
}

template <class Histogram>
void rejected(CSVReader &reader, const std::string &text, const std::string &reason)
{
    Histogram hist;
    const std::string path = write(text);
    try { reader.read_record(hist, path); }
    catch (const std::runtime_error &error)
    {
        const std::string message = error.what();
        require(message.find(path) != std::string::npos && message.find(reason) != std::string::npos,
                "message '" + message + "' lacks '" + reason + "'");
        return;
    }
    require(false, "accepted: " + text);
}

double at(const TH1F &hist, double x) { return hist.GetBinContent(hist.GetXaxis()->FindFixBin(x)); }
} // namespace

int main()
{
    folder = (std::filesystem::temp_directory_path() / "cocoa-csv-XXXXXX").string();
    if (!mkdtemp(folder.data())) { std::perror("mkdtemp"); return 1; }
    TH1::AddDirectory(false);
    CSVReader reader;   // reads the shipped tables

    // Every row of the shipped tables, including the first one.
    const std::vector<const TH1F *> shipped = {&reader.hits_sigma_A0, &reader.hits_sigma_Z0, &reader.hits_sigma_QP,
                                               &reader.hits_sigma_Theta, &reader.hits_sigma_Phi, &reader.hist_recon_eff};
    for (std::size_t i = 0; i < shipped.size(); ++i)
    {
        std::istringstream text(reader.Tables().at(i).text);
        std::string line;
        std::getline(text, line);
        int rows = 0;
        while (std::getline(text, line))
        {
            const std::size_t comma = line.find(',');
            if (comma == std::string::npos) continue;
            ++rows;
            require(shipped[i]->GetBinLowEdge(rows) == std::stod(line) &&
                    shipped[i]->GetBinContent(rows) == std::stof(line.substr(comma + 1)),
                    reader.Tables()[i].path + " row " + std::to_string(rows));
        }
        require(rows > 0 && rows == shipped[i]->GetNbinsX(), reader.Tables()[i].path + ": number of bins");
    }
    require(reader.Tables().size() == 8 && reader.TablesMD5().size() == 32, "eight tables recorded");
    require(CSVReader().TablesMD5() == reader.TablesMD5(), "same tables, same MD5");

    // Valid forms: byte-order mark, CRLF, blank lines, blanks, no final newline.
    for (const std::string &text : {std::string("pt,eff\n0,1.0\n700,0.5\n"), std::string("\xEF\xBB\xBFpt,eff\r\n0,1.0\r\n\r\n700,0.5\r\n"),
                                    std::string("pt , eff\n 0 , 1.0 \n  \n700,0.5")})
    {
        TH1F hist;
        reader.read_record(hist, write(text), 0., 1.);
        require(hist.GetNbinsX() == 2 && at(hist, 500.) == 1. && at(hist, 0.) == 1. && at(hist, 700.) == 0.5 && at(hist, 1e10) == 0.5,
                "bins of: " + text);
    }

    // Without a header the first bin was lost.
    for (const char *text : {"0,1.0\n700,0.5\n", "\xEF\xBB\xBF" "0,1.0\r\n700,0.5\r\n", " 0 , 1.0\n700,0.5\n", "0,high\n700,0.5\n",
                             "low,1.0\n700,0.5\n", "-1e3,1\n700,0.5\n", "nan,1\n700,0.5\n"})
        rejected<TH1F>(reader, text, "line 1: '");
    rejected<TH1F>(reader, "0,1.0\n700,0.5\n", "the first line must be a header");
    for (const char *text : {"\n0,1.0\n", "pt\n0,1.0\n", "pt,eff,\n0,1.0\n", "pt;eff\n0,1.0\n"})
        rejected<TH1F>(reader, text, "line 1: the header must name 2 columns");
    rejected<TH1F>(reader, "", "the file is empty");
    rejected<TH1F>(reader, "pt,eff\n\n", "the file has no data rows");

    // Trailing empty fields, in the first, a middle and the last row.
    for (const char *end : {"\n", "\r\n", ""})
    {
        const std::string e = end;
        rejected<TH1F>(reader, "pt,eff\n0,1.0," + e, "line 2: expected 2 columns, found 3");
        rejected<TH1F>(reader, "pt,eff\n0,1.0\n700,0.5,," + e, "line 3: expected 2 columns, found 4");
        rejected<TH3F>(reader, "x,y,z,v\n0,0,0,1\n1,0,0,2," + e, "line 3: expected 4 columns, found 5");
        rejected<TH3F>(reader, "x,y,z,v\n0,0,0," + e, "line 2: '' is not a finite number");
    }
    rejected<TH1F>(reader, "pt,eff\n0\n", "line 2: expected 2 columns, found 1");
    rejected<TH1F>(reader, "pt,eff\n0,\n", "line 2: '' is not a finite number");
    rejected<TH1F>(reader, "pt,eff\n,1\n", "line 2: '' is not a finite number");

    // Contents must fit a float.
    for (const char *value : {"1e40", "-1e40", "3.5e38", "1e-50", "-1e-50"})
    {
        rejected<TH1F>(reader, std::string("pt,s\n0,1\n5,") + value + "\n", std::string("line 3: value ") + value + " is outside");
        rejected<TH3F>(reader, std::string("x,y,z,v\n0,0,0,") + value + "\n", std::string("line 2: value ") + value + " is outside");
    }
    for (const char *value : {"inf", "nan", "1e400"})
        rejected<TH1F>(reader, std::string("pt,s\n0,") + value + "\n", "is not a finite number");
    for (const double value : {3.4e38, -3.4e38, 1e-40, 0.})
    {
        std::ostringstream text;
        text << "pt,s\n0," << value << "\n";
        TH1F hist;
        reader.read_record(hist, write(text.str()));
        require(hist.GetBinContent(1) == static_cast<float>(value) && std::isfinite(hist.GetBinContent(1)), "value " + text.str());
    }
    // Edges stay below the end of the last bin, on every axis.
    rejected<TH1F>(reader, "pt,s\n0,1\n1e11,1\n", "line 3: bin edge 1e11 must be below 1e11");
    for (const char *row : {"1e40,0,0,1", "0,1e40,0,1", "0,0,1e40,1"})
        rejected<TH3F>(reader, std::string("x,y,z,v\n0,0,0,1\n") + row + "\n", "line 3: bin edge 1e40");

    // Edges that a float cannot hold exactly (they were compared as float).
    TH3F hist;
    reader.read_record(hist, write("x,y,z,v\n0.1,0.3,0.7,1\n0.2,0.3,0.7,2\n0.1,0.6,0.7,3\n0.2,0.6,0.7,4\n"));
    require(hist.GetNbinsX() == 2 && hist.GetNbinsY() == 2 && hist.GetNbinsZ() == 1 && hist.GetBinContent(1, 1, 1) == 1 &&
            hist.GetBinContent(2, 1, 1) == 2 && hist.GetBinContent(1, 2, 1) == 3 && hist.GetBinContent(2, 2, 1) == 4, "3D table");

    std::filesystem::remove_all(folder);
    if (failures == 0) std::cout << "PASS csv_reader\n";
    return failures ? 1 : 0;
}
