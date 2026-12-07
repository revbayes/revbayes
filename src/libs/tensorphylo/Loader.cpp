/*
 * Loader.cpp
 *
 *  Created on: Mar 12, 2020
 *      Author: xaviermeyer
 */

#include "Loader.h"
#include "RbException.h"

#include <cassert>
#include <iostream>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <filesystem>
#include <optional>

#include <boost/dll.hpp>
#include <boost/dll/import.hpp> // for import_alias
#include <boost/system/error_code.hpp>

using boost::system::error_code;
namespace fs = std::filesystem;

namespace Plugin {

const std::string Loader::DEFAULT_PLUGIN_PATH(".plugins");
const std::string Loader::PLUGIN_TENSORPHYLO_NAME("libTensorPhylo");

Loader::Loader() {
}

Loader::~Loader() {
}

bool Loader::isTensorPhyloLoaded() {
	return pluginTensorPhylo.is_loaded();
}

bool Loader::loadTensorPhylo()
{
    std::optional<fs::path> home;
    if (auto HOME = std::getenv ("HOME"))
        home = HOME;
    else if (auto USERPROFILE = std::getenv("USERPROFILE"))  // for windows
        home = USERPROFILE;

    if (not home)
        throw RbException("Path to your home folder not found.\nProvide the full path to the folder containing the TensorPhylo library.");

    auto pluginPath = *home / DEFAULT_PLUGIN_PATH;

    return loadTensorPhylo( pluginPath );
}


bool Loader::loadTensorPhylo(const fs::path &pluginPath) {

    // Checking for the plugin folder
    if(!fs::is_directory(pluginPath)) {
        throw RbException()<<"The folder "<<pluginPath<<" doesn't exist.";
        return false;
    }

    // Listing all files
    std::vector<fs::directory_entry> vecPlugins;
    copy(fs::directory_iterator(pluginPath), fs::directory_iterator(), std::back_inserter(vecPlugins));

    // Look for TensorPhylo
    bool found = false;
    fs::path tensorPhyloPath;
    for(auto& dir_entry: vecPlugins) {
        std::string filePath(dir_entry.path().string());
        if(filePath.find(PLUGIN_TENSORPHYLO_NAME) != std::string::npos &&
           (filePath.find(".so") != std::string::npos ||
            filePath.find(".dylib") != std::string::npos ||
            filePath.find(".dll") != std::string::npos)) {
            found =  true;
            tensorPhyloPath = filePath;
        }
    }

    if(!found) {
        throw RbException("Library libTensorPhylo not found in the given folder.");
        return false;
    }

    boost::dll::shared_library candidate;
    try {
        candidate.load(tensorPhyloPath, boost::dll::load_mode::append_decorations);
    } catch(const std::exception& e) {
        throw RbException("TensorPhylo failed to load.");
        return false;
    }

    // Legacy plugins have incompatible virtual method layouts. Check the library before
    // creating a handler or calling any method on it.
    constexpr unsigned required_version = 2;
    const char* symbol = "tensorPhyloInterfaceVersion";
    if (!candidate.has(symbol))
        throw RbException() << tensorPhyloPath << " is a legacy TensorPhylo plugin. "
                            << "Load a plugin with interface version 2 using loadPlugin(\"TensorPhylo\", path=...).";
    const unsigned version = candidate.get<unsigned()>(symbol)();
    if (version != required_version)
        throw RbException() << tensorPhyloPath << " provides TensorPhylo interface " << version
                            << ". Load a plugin with interface version 2 using loadPlugin(\"TensorPhylo\", path=...).";
    pluginTensorPhylo = std::move(candidate);
    return true;
}

TensorPhylo::DistributionHandlerSharedPtr Loader::createTensorPhyloLik() const {
    if (!pluginTensorPhylo.is_loaded())
        throw RbException("TensorPhylo is not loaded (use loadPlugin(...)).");

    typedef std::shared_ptr<TensorPhylo::Interface::DistributionHandler> (TensorDistributionHandler_create_t)();
    std::function<TensorDistributionHandler_create_t> creator;

    try {
        creator = boost::dll::import_alias<TensorDistributionHandler_create_t>(pluginTensorPhylo, "createTensorPhyloDistributionHandler");
    } catch(const std::exception& e) {
        std::cerr << "Something unexpected happened while trying to create a TensorPhylo likelihood: " << e.what() << std::endl;
    }

    std::shared_ptr<TensorPhylo::Interface::DistributionHandler> tpHandler = creator();

    return tpHandler;
}


} /* namespace Plugin */
