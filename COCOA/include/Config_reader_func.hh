#ifndef __CONFIG_READER_FUNC_H__
#define __CONFIG_READER_FUNC_H__

// #include "Config_reader_var.hh"
#include "G4SystemOfUnits.hh"
#include "globals.hh" // used for G4int, double
#include <string>
#include <json/json.h>
#include "G4NistManager.hh"
#include "Config_reader_var.hh"


class Config_reader_func
{
    public:
        // read_tracker_variation = false skips Geometry_definition.Tracker_geometry_variation
        // (used when the variation is given on the command line instead).
        Config_reader_func(std::string path, Config_reader_var &config_var, bool read_tracker_variation = true);
    private:
        Json::Value configs;
        void Fill_1D_vector(const Json::Value& Json_list, std::vector<std::vector<long double>>& vec);
        void Fill_1D_vector(const Json::Value &Json_list, std::vector<float> &vec);
        void Fill_1D_vector(const Json::Value &Json_list, std::vector<int> &vec);
        void Fill_1D_vector(const Json::Value& Json_list, std::vector<std::vector<int>>& vec);
        void Fill_1D_vector(const Json::Value& Json_list, std::vector<std::string>& vec);
        void Fill_2D_vector(const Json::Value& Json_list, std::vector< std::vector<long double> >& vec);
        void Fill_2D_vector(const Json::Value& Json_list, std::vector< std::vector<int> >& vec);
        G4Material *Material_build(std::string name);
        void Check_calorimeter_lists(const std::string &path, bool high_granularity);
        void Check_calorimeter_material(const std::string &path, const std::string &name);

};

// Resolve a file named in a configuration: absolute or existing relative to
// the working directory first, otherwise relative to the configuration file.
std::string Resolve_relative_path(const std::string &file, const std::string &config_path);






#endif // __CONFIG_READER_FUNC_H__