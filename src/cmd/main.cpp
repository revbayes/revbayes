#include <cstdio>
#include <cstdlib>

#include "RbGTKGui.h"
#include "Workspace.h"


int main( int argc, char *argv[] )
{
    
    RevBayesGTK::RbGTKGui& gui = RevBayesGTK::RbGTKGui::globalInstanceGUI();
    gui.start(argc, argv);

    RevLanguage::Workspace::userWorkspace().clear();
    RevLanguage::Workspace::globalWorkspace().clear();
    
    return 0;
}
