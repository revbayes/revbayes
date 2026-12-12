#include <utility>
#include <memory>
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include "Func_readTrace.h"

#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "ArgumentRule.h"
#include "Delimiter.h"
#include "ModelVector.h"
#include "Probability.h"
#include "RbException.h"
#include "RbFileManager.h"
#include "RlString.h"
#include "StringUtilities.h"
#include "RlTrace.h"
#include "RlUserInterface.h"
#include "WorkspaceVector.h"
#include "Argument.h"
#include "ArgumentRules.h"
#include "Integer.h"
#include "Natural.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlFunction.h"
#include "Trace.h"
#include "TraceNumeric.h"
#include "TypeSpec.h"
#include "WorkspaceToCoreWrapperObject.h"


using namespace RevLanguage;

/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Func_readTrace* Func_readTrace::clone( void ) const
{
    
    return new Func_readTrace( *this );
}


/** Execute function */
RevPtr<RevVariable> Func_readTrace::execute( void )
{
    // get the column delimiter
    const std::string& delimiter       = valueForRevType<RlString>(args[1].getVariable());
    // get burnin
    RevObject&         b               = args[2].getVariable()->getRevObject();
    // get the thinning frequency
    std::int64_t       thinning        = valueForRevType<Natural>(args[3].getVariable());
    // get the number of runs
    std::int64_t       nruns           = valueForRevType<Natural>(args[4].getVariable());
    
    std::vector<RevBayesCore::path> vectorOfFileNames;
    
    if ( args[0].getVariable()->getRevObject().isType( ModelVector<RlString>::getClassTypeSpec() ) )
    {
        if (nruns > 1)
        {
            throw RbException("Specify only a single base filename when nruns > 1");
        }

        const ModelVector<RlString>& fn = valueForRevType<ModelVector<RlString>>(args[0].getVariable());
        std::vector<RevBayesCore::path> tmp;
        for (size_t i = 0; i < fn.size(); i++)
        {
            RevBayesCore::path filepath = fn[i];
            
            if ( not RevBayesCore::exists(filepath) )
            {
                std::string errorStr = "";
                RevBayesCore::formatError(filepath, errorStr);
                throw RbException(errorStr);
            }
            
            if ( RevBayesCore::is_directory(filepath))
            {
                RevBayesCore::setStringWithNamesOfFilesInDirectory( filepath, tmp );
            }
            else
            {
                tmp.push_back( filepath );
            }
        }
        
        for (size_t i = 0; i < tmp.size(); i++)
        {
            vectorOfFileNames.push_back(tmp[i]);
        }
        std::set<RevBayesCore::path> s( vectorOfFileNames.begin(), vectorOfFileNames.end() );
        vectorOfFileNames.assign( s.begin(), s.end() );
    }
    else
    {
        RevBayesCore::path trace_file_name = valueForRevType<RlString>(args[0].getVariable());
        
        for (size_t i = 0; i < nruns; i++)
        {
            auto filepath = trace_file_name;
            if (nruns > 1)
            {
                string run_tag = "_run_" + StringUtilities::to_string(i+1);
                filepath = RevBayesCore::appendToStem(filepath, run_tag);
            }
            
            // check that the file/path name has been correctly specified
            if ( not RevBayesCore::exists(filepath))
            {
                std::string errorStr = "";
                RevBayesCore::formatError(filepath, errorStr);
                throw RbException(errorStr);
            }
            
            // set up a vector of strings containing the name or names of the files to be read
            if (RevBayesCore::is_directory( filepath ))
            {
                RevBayesCore::setStringWithNamesOfFilesInDirectory( filepath, vectorOfFileNames );
            }
            else
            {
                vectorOfFileNames.push_back( filepath );
            }
        }
    }
        
    std::vector< std::vector<RevBayesCore::TraceNumeric> > data;

    // Set up a map with the file name to be read as the key and the file type as the value. Note that we may not
    // read all of the files in the vector called "vectorOfFileNames" because some of them may not be in a format
    // that can be read.

    for (size_t i = 0; i < vectorOfFileNames.size(); i++)
    {
        RevBayesCore::path filename = vectorOfFileNames[i];
        bool hasHeaderBeenRead = false;
        
        /* Open file */
        std::ifstream inFile( filename.string() );
        
        if ( !inFile )
            throw RbException()<<"Could not open file "<<filename;
            
        /* Initialize */
        std::string commandLine;
        RBOUT("Processing file \"" + filename.string() + "\"");
        size_t n_samples = 0;
        
        std::vector<RevBayesCore::TraceNumeric> single_trace;
            
        /* Command-processing loop */
        while ( inFile.good() )
        {
            // Read a line
            std::string line;
            RevBayesCore::safeGetline(inFile, line);
                
            // skip empty lines
            //line = stringByTrimmingCharactersInSet:[NSCharacterSet whitespaceAndNewlineCharacterSet]];
            if (line.length() == 0)
            {
                continue;
            }
                
            // removing comments
            if (line[0] == '#')
            {
                continue;
            }
                
            // splitting every line into its columns
            std::vector<std::string> columns;
            StringUtilities::stringSplit(line, delimiter, columns);
                
            // we assume a header at the first line of the file
            if (!hasHeaderBeenRead)
            {
                for (size_t j = 0; j < columns.size(); j++)
                {
                    RevBayesCore::TraceNumeric t;
                        
                    std::string parmName = columns[j];
                    t.setParameterName(parmName);
                    t.setFileName( filename );
                        
                    single_trace.push_back( t );
                }
                    
                hasHeaderBeenRead = true;
                continue;
            }
            
            // increase our sample counter
            ++n_samples;
            
            // we need to check if we skip this sample in case of thinning.
            if ( (n_samples-1) % thinning > 0 )
            {
                continue;
            }
            
            // adding values to the Traces
            for (size_t j = 0; j < columns.size(); j++)
            {
                RevBayesCore::TraceNumeric& t = single_trace[j];
                std::string tmp = columns[j];
                double d = atof( tmp.c_str() );
                t.addObject(d);
            }
        }
        
        data.push_back( single_trace );
    }

    // Fill one file's result in place, whether it is returned alone or inside a vector of runs.
    auto fill_trace = [&b](WorkspaceVector<Trace>& result, std::vector<RevBayesCore::TraceNumeric>& columns)
    {
        auto& traces = result.getValue();
        traces.reserve(columns.size());
        for (auto& column : columns)
        {
            int burnin = 0;
            if ( b.isType( Integer::getClassTypeSpec() ) )
            {
                burnin = (int)cast_to_derived<const Integer &>(b).getValue();
            }
            else
            {
                double burninFrac = cast_to_derived<const Probability &>(b).getValue();
                burnin = int( floor( column.size()*burninFrac ) );
            }

            column.computeStatistics();
            Trace& trace = traces.emplace_back(column);
            trace.getValue().setBurnin(burnin);
        }
    };

    // Return a vector of traces for one file, or a vector of vectors otherwise.
    if (data.size() == 1)
    {
        auto result = std::make_unique<WorkspaceVector<Trace>>();
        fill_trace(*result, data.front());
        return new RevVariable(std::move(result));
    }

    auto result = std::make_unique<WorkspaceVector<WorkspaceVector<Trace>>>();
    auto& runs = result->getValue();
    runs.reserve(data.size());
    for (auto& columns : data)
        fill_trace(runs.emplace_back(), columns);
    return new RevVariable(std::move(result));
}


/** Get argument rules */
const ArgumentRules& Func_readTrace::getArgumentRules( void ) const
{
    
    static ArgumentRules argumentRules = ArgumentRules();
    static bool rules_set = false;
    
    if (!rules_set)
    {
        
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "file"     , RlString::getClassTypeSpec(), "Name of the file.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
        argumentRules.push_back( std::make_shared<const Delimiter>() );

        std::vector<TypeSpec> burninTypes;
        burninTypes.push_back( Probability::getClassTypeSpec() );
        burninTypes.push_back( Integer::getClassTypeSpec() );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "burnin"   , burninTypes     , "The fraction/number of samples to discard as burnin.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Probability>(0.25) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "thinning", Natural::getClassTypeSpec(), "The frequency of samples to read, i.e., we will only used every n-th sample where n is defined by this argument.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );
        argumentRules.push_back( std::make_shared<const ArgumentRule>( "nruns", Natural::getClassTypeSpec(), "The number of trace files with the same basename (i.e. the number of filenames with pattern <file>_run_<n>.log)", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );

        rules_set = true;
    }
    
    return argumentRules;
}


/** Get Rev type of object */
const std::string& Func_readTrace::getClassType(void)
{
    
    static std::string rev_type = "Func_readTrace";
    
	return rev_type; 
}


/** Get class type spec describing type of object */
const TypeSpec& Func_readTrace::getClassTypeSpec(void)
{
    
    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( Function::getClassTypeSpec() ) );
    
	return rev_type_spec; 
}


/**
 * Get the primary Rev name for this function.
 */
std::string Func_readTrace::getFunctionName( void ) const
{
    // create a name variable that is the same for all instance of this class
    std::string f_name = "readTrace";
    
    return f_name;
}


/** Get type spec */
const TypeSpec& Func_readTrace::getTypeSpec( void ) const
{
    
    static TypeSpec type_spec = getClassTypeSpec();
    
    return type_spec;
}


/** Get return type */
const TypeSpec& Func_readTrace::getReturnType( void ) const
{
    static TypeSpec return_typeSpec = WorkspaceVector<Trace>::getClassTypeSpec();
    return return_typeSpec;
}


