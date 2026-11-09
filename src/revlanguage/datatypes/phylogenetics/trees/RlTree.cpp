#include <utility>
#include <memory>
#include "TimeInterval.h"
#include "TypeUtilities.h"
#include "RevTypeUtilities.h"
#include <sstream>
#include <cstddef>
#include <string>
#include <vector>

#include "ModelVector.h"
#include "Natural.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlBoolean.h"
#include "RlClade.h"
#include "RlTree.h"
#include "RlMemberFunction.h"
#include "RlString.h"
#include "RlTaxon.h"
#include "RealPos.h"
#include "TopologyNode.h"
#include "TreeUtilities.h"
#include "TypeSpec.h"
#include "Argument.h"
#include "ArgumentRule.h"
#include "ArgumentRules.h"
#include "Clade.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "MemberFunction.h"
#include "MemberProcedure.h"
#include "MethodTable.h"
#include "ModelObject.h"
#include "RbBoolean.h"
#include "RbVector.h"
#include "RbVectorImpl.h"
#include "Real.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlConstantNode.h"
#include "RlDeterministicNode.h"
#include "RlTypedFunction.h"
#include "RlUtils.h"
#include "Taxon.h"
#include "Tree.h"
#include "TypedDagNode.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

using namespace RevLanguage;

/** Default constructor */
Tree::Tree(void) : ModelObject<RevBayesCore::Tree>()
{

    initMethods();

}

/** Construct from core pointer */
Tree::Tree(RevBayesCore::Tree *t) : ModelObject<RevBayesCore::Tree>( t )
{

    initMethods();

}

/** Construct from core reference */
Tree::Tree(const RevBayesCore::Tree &t) : ModelObject<RevBayesCore::Tree>( new RevBayesCore::Tree( t ) )
{

    initMethods();

}

/** Construct from core DAG node */
Tree::Tree(RevBayesCore::TypedDagNode<RevBayesCore::Tree> *n) : ModelObject<RevBayesCore::Tree>( n )
{

    initMethods();

}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'b'.
 *
 * \return A new copy of the process.
 */
Tree* Tree::clone(void) const
{

    return new Tree(*this);
}


/* Map calls to member methods */
RevLanguage::RevPtr<RevLanguage::RevVariable> Tree::executeMethod(std::string const &name, const std::vector<Argument> &args, bool &found)
{
    
    
    if ( name == "addFossil" )
    {
        found = true;
        
        const RevBayesCore::Taxon& taxon = valueForRevType<Taxon>(args[0].getVariable());
        RevBayesCore::Clade tmp;
        if ( args[1].getVariable()->getRevObject().isType( ModelVector<Taxon>::getClassTypeSpec() ) )
        {
            const std::vector<RevBayesCore::Taxon> &taxa = valueForRevType<ModelVector<Taxon>>(args[1].getVariable());
            tmp = RevBayesCore::Clade( taxa );
        }
        else if ( args[1].getVariable()->getRevObject().isType( Clade::getClassTypeSpec() ) )
        {
            tmp = valueForRevType<Clade>(args[1].getVariable());
        }
        tmp.resetTaxonBitset( this->dag_node->getValue().getTaxonBitSetMap() );
        RevBayesCore::TopologyNode& n = this->dag_node->getValue().getMrca( tmp );
        
        RevBayesCore::TopologyNode& p = n.getParent();
        
        RevBayesCore::TopologyNode* new_p = new RevBayesCore::TopologyNode();
        RevBayesCore::TopologyNode* new_f = new RevBayesCore::TopologyNode(taxon, this->dag_node->getValue().getNumberOfTips()+1);

        // Unconstrained tips start at age zero.
        const auto& interval = taxon.getAgeRange();
        const double interval_age = interval ? interval->getMin() : 0.0;
        new_f->setAge(interval_age);
        double max_child_age = (interval_age > n.getAge() ? interval_age : n.getAge());
        if ( p.getAge() < max_child_age )
        {
            RevBayesCore::TreeUtilities::rescaleTree(this->dag_node->getValue().getRoot(), max_child_age / p.getAge() + 0.5);
            max_child_age = (interval_age > n.getAge() ? interval_age : n.getAge());
        }
        
        new_p->setAge( (p.getAge() - max_child_age) / 2.0 + max_child_age);
        
        new_p->addChild( new_f );
        new_p->addChild( &n );
        p.removeChild( &n );
        p.addChild( new_p );
        new_p->setParent( &p );
        new_f->setParent( new_p );
        n.setParent( new_p );
        
        this->dag_node->getValue().setRoot( &this->dag_node->getValue().getRoot(), true);
        this->dag_node->getValue().resetTaxonBitSetMap();
        
        return NULL;
    }
    else if ( name == "calculateEDR" )
    {
        found = true;
        std::vector<double> edr = RevBayesCore::TreeUtilities::calculateEDR( dag_node->getValue() );
        return new RevVariable( std::make_unique<ModelVector<RealPos>>(edr) );
    }
    else if (name == "dropTip")
    {
        found = true;

        const RevObject &taxon = args[0].getVariable()->getRevObject();
        std::string taxon_name = "";
        if ( taxon.isType( RlString::getClassTypeSpec() ) )
        {
            taxon_name = cast_to_derived<const RlString&>( taxon ).getValue();
        }
        else
        {
            taxon_name = cast_to_derived<const Taxon&>( taxon ).getValue().getSpeciesName();
        }

        this->dag_node->getValue().dropTipNodeWithName( taxon_name );

        return NULL;
    }
    else if (name == "getClade")
    {
        found = true;
        
        RevBayesCore::Clade tmp;
        
        if ( args[0].getVariable()->getRevObject().isType( ModelVector<Taxon>::getClassTypeSpec() ) )
        {
            const std::vector<RevBayesCore::Taxon> &taxa = valueForRevType<ModelVector<Taxon>>(args[0].getVariable());
            tmp = RevBayesCore::Clade( taxa );
        }
        else if ( args[0].getVariable()->getRevObject().isType( Clade::getClassTypeSpec() ) )
        {
            tmp = valueForRevType<Clade>(args[0].getVariable());
        }
        
        tmp.resetTaxonBitset( this->dag_node->getValue().getTaxonBitSetMap() );
        RevBayesCore::Clade c = this->dag_node->getValue().getMrca( tmp ).getClade();
        return new RevVariable( std::make_unique<Clade>(c) );
    }
    else if ( name == "getDescendantTaxa" )
    {
        found = true;
        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        RevBayesCore::Tree &tree = dag_node->getValue();
        std::vector<RevBayesCore::Taxon> t = tree.getNode(index).getClade().getTaxa();
        return new RevVariable( std::make_unique<ModelVector<Taxon>>(t) );
    }
    else if ( name == "getIndices" )
    {
        found = true;
        RevBayesCore::Tree &tree = dag_node->getValue();
        std::vector<std::int64_t> indices = tree.getNodeIndices();
        return new RevVariable( std::make_unique<ModelVector<Natural>>(indices) );
    }
    else if ( name == "getInverseES" )
    {
        found = true;
        std::vector<double> es = RevBayesCore::TreeUtilities::getInverseES( dag_node->getValue() );
        return new RevVariable( std::make_unique<ModelVector<RealPos>>(es) );
    }
    else if (name == "getNodeIndex")
    {
        found = true;
        
        RevBayesCore::Clade tmp = valueForRevType<Clade>(args[0].getVariable());
        
        tmp.resetTaxonBitset( this->dag_node->getValue().getTaxonBitSetMap() );
        
        return new RevVariable( std::make_unique<Natural>(this->dag_node->getValue().getMrca( tmp ).getIndex() + 1) );
    }
    else if ( name == "getPSSP" )
    {
        found = true;
        const AbstractHomologousDiscreteCharacterData c = valueForRevType<AbstractHomologousDiscreteCharacterData>(args[0].getVariable());
        size_t state_index = valueForRevType<Natural>(args[1].getVariable());

        std::vector<double> bl = RevBayesCore::TreeUtilities::getPSSP( dag_node->getValue(), c.getValue(), state_index );
        return new RevVariable( std::make_unique<ModelVector<RealPos>>(bl) );
    }
    else if (name == "getRootIndex")
    {
        found = true;
        RevBayesCore::Tree &tree = dag_node->getValue();
        std::int64_t n = tree.getRoot().getIndex() + 1;
        return new RevVariable( std::make_unique<Natural>(n) );
    }
    else if (name == "isBinary")
    {
        found = true;

        bool tf = this->dag_node->getValue().isBinary();
        return new RevVariable( std::make_unique<RlBoolean>(tf) );
    }
    else if (name == "isInternal")
    {
        found = true;

        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;

        bool tf = this->dag_node->getValue().getNode((size_t)index).isInternal();
        return new RevVariable( std::make_unique<RlBoolean>(tf) );
    }
    else if (name == "isRooted")
    {
        found = true;
        
        bool tf = this->dag_node->getValue().isRooted();
        return new RevVariable( std::make_unique<RlBoolean>(tf) );
    }
    else if (name == "names" || name == "taxa")
    {
        found = true;

        std::vector<RevBayesCore::Taxon> t = this->dag_node->getValue().getTaxa();
        return new RevVariable( std::make_unique<ModelVector<Taxon>>(t) );
    }
    else if (name == "nodeName")
    {
        found = true;

        std::int64_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
        const std::string& n = this->dag_node->getValue().getNode((size_t)index).getName();
        return new RevVariable( std::make_unique<RlString>(n) );
    }
    else if (name == "offset")
    {
        found = true;

        double f = valueForRevType<RealPos>(args[0].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        RevBayesCore::TreeUtilities::offsetTree(tree.getRoot(), f);
        
        return NULL;
    }
    else if (name == "removeDuplicateTaxa")
    {
        found = true;

        RevBayesCore::Tree &tree = dag_node->getValue();
        tree.removeDuplicateTaxa();

        return NULL;
    }
    else if (name == "renumberNodes")
    {
        found = true;
        const RevBayesCore::Tree &reference = valueForRevType<Tree>(args[0].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        tree.renumberNodes(reference);
        return NULL;
    }
    else if (name == "reroot")
    {
        found = true;
        
        bool make_bifurcating = valueForRevType<RlBoolean>(args[1].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        
        if ( args[0].getVariable()->getRevObject().isType( RlString::getClassTypeSpec() ) )
        {
            const std::string &outgr_leaf = valueForRevType<RlString>(args[0].getVariable());
            tree.reroot(outgr_leaf, make_bifurcating, true);
        }
        else if ( args[0].getVariable()->getRevObject().isType( Clade::getClassTypeSpec() ) )
        {
            const RevBayesCore::Clade &outgr_clade = valueForRevType<Clade>(args[0].getVariable());
            tree.reroot(outgr_clade, make_bifurcating, true);
        }
        
        return NULL;
    }
    else if (name == "rescale")
    {
        found = true;

        double f = valueForRevType<RealPos>(args[0].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        RevBayesCore::TreeUtilities::rescaleTree(tree.getRoot(), f);

        return NULL;
    }
    else if (name == "resolveMultifurcations")
    {
        found = true;
        
        bool resolve_root = valueForRevType<RlBoolean>(args[0].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        tree.resolveMultifurcations( resolve_root );
        
        return NULL;
    }
    else if (name == "setBranchLength")
    {
        found = true;

        const RevObject& current = args[0].getVariable()->getRevObject();
        if ( current.isType( Natural::getClassTypeSpec() ) )
        {
            size_t index = valueForRevType<Natural>(args[0].getVariable()) - 1;
            const RevObject& new_value = args[1].getVariable()->getRevObject();
            if ( new_value.isType( RealPos::getClassTypeSpec() ) )
            {
                double value = cast_to_derived<const RealPos&>( new_value ).getValue();
                RevBayesCore::Tree &tree = dag_node->getValue();
                
                double used_age = tree.getRoot().doesUseAges();
                tree.getRoot().setUseAges(false, true);
                tree.getNode(index).setBranchLength(value);
                tree.getRoot().setUseAges(used_age, true);
            }
        }
        return NULL;
    }
    else if (name == "setNegativeConstraint")
    {
        found = true;

        double tf = valueForRevType<RlBoolean>(args[0].getVariable());
        RevBayesCore::Tree &tree = dag_node->getValue();
        tree.setNegativeConstraint(tf);
        // RevBayesCore::TreeUtilities::rescaleTree(&tree, &tree.getRoot(), f);

        return NULL;
    }
    else if (name == "setTaxonName")
    {
        found = true;

        const RevObject& current = args[0].getVariable()->getRevObject();
        if ( current.isType( RlString::getClassTypeSpec() ) )
        {
            std::string n = std::string( cast_to_derived<const RlString&>( current ).getValue() );
            const RevObject& new_name = args[1].getVariable()->getRevObject();
            if ( new_name.isType( RlString::getClassTypeSpec() ) )
            {
                std::string name = std::string( cast_to_derived<const RlString&>( new_name ).getValue() );
                getDagNode()->getValue().setTaxonName( n ,name );
                // std::cout << "new name: "<< dagNode->getValue().getTaxonData( n ).getTaxonName() << std::endl;
            }
        }
        return NULL;
    }
    else if (name == "suppressOutdegreeOneNodes")
    {
        found = true;
        bool replace = valueForRevType<RlBoolean>(args[0].getVariable());
        
        RevBayesCore::Tree &tree = dag_node->getValue();
        tree.suppressOutdegreeOneNodes( replace );
        
        return NULL;
    }
    else if (name == "tipIndex")
    {
        found = true;

        std::string tip_name = "";
        if ( args[0].getVariable()->getRevObject().getType() == RlString::getClassType() )
        {
            tip_name = valueForRevType<RlString>(args[0].getVariable());
        }
        else if ( args[0].getVariable()->getRevObject().getType() == Taxon::getClassType() )
        {
            tip_name = valueForRevType<Taxon>(args[0].getVariable()).getSpeciesName();
        }
        std::int64_t index = this->dag_node->getValue().getTipNodeWithName( tip_name ).getIndex() + 1;
        return new RevVariable( std::make_unique<Natural>(index) );
    }

    return ModelObject<RevBayesCore::Tree>::executeMethod( name, args, found );
}


/** Get Rev type of object */
const std::string& Tree::getClassType(void)
{

    static std::string rev_type = "Tree";

    return rev_type;
}


/** Get class type spec describing type of object */
const TypeSpec& Tree::getClassTypeSpec(void)
{

    static TypeSpec rev_type_spec = TypeSpec( getClassType(), new TypeSpec( RevObject::getClassTypeSpec() ) );

    return rev_type_spec;
}



/** Get type spec */
const TypeSpec& Tree::getTypeSpec( void ) const
{

    static TypeSpec type_spec = getClassTypeSpec();

    return type_spec;
}


/**
 * Initialize the member methods.
 */
void Tree::initMethods( void )
{
    ArgumentRules* add_fossil_arg_rules = new ArgumentRules();
    add_fossil_arg_rules->push_back( std::make_shared<const ArgumentRule>( "fossil", Taxon::getClassTypeSpec(), "The fossil taxon.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    std::vector<TypeSpec> add_fossil_clade_types;
    add_fossil_clade_types.push_back( ModelVector<Taxon>::getClassTypeSpec() );
    add_fossil_clade_types.push_back( Clade::getClassTypeSpec() );
    add_fossil_arg_rules->push_back( std::make_shared<const ArgumentRule>( "clade", add_fossil_clade_types, "Vector of some/all of the taxa included in the clade.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("addFossil", RlUtils::Void, add_fossil_arg_rules) );
    
    ArgumentRules* isBinaryArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("isBinary", RlBoolean::getClassTypeSpec(), isBinaryArgRules) );

    ArgumentRules* isInternalArgRules = new ArgumentRules();
    isInternalArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("isInternal", RlBoolean::getClassTypeSpec(), isInternalArgRules) );
    
    ArgumentRules* isRootedArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("isRooted", RlBoolean::getClassTypeSpec(), isRootedArgRules) );

    ArgumentRules* same_topology_arg_rules = new ArgumentRules();
    same_topology_arg_rules->push_back(        std::make_shared<const ArgumentRule>("tree"    , Tree::getClassTypeSpec(), "The reference tree.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, RlBoolean>>("hasSameTopology", this, same_topology_arg_rules) );

    ArgumentRules* nnodesArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("nnodes", this, nnodesArgRules) );
    
    ArgumentRules* nbranchesArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("nbranches", this, nbranchesArgRules) );

    ArgumentRules* ntipsArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("ntips", this, ntipsArgRules) );

    ArgumentRules* fitchArgRules = new ArgumentRules();
    fitchArgRules->push_back( std::make_shared<const ArgumentRule>( "characters", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The character alignment from which to compute the Fitch Score.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("fitchScore", this, fitchArgRules) );

    ArgumentRules* psArgRules = new ArgumentRules();
    psArgRules->push_back( std::make_shared<const ArgumentRule>( "characters", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The character alignment to use when computing the Parsimoniously Same State Paths (PSSP).", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    psArgRules->push_back( std::make_shared<const ArgumentRule>( "stateIndex", Natural::getClassTypeSpec(), "The state index.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("getPSSP", ModelVector<RealPos>::getClassTypeSpec(), psArgRules) );

    ArgumentRules* edrArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("calculateEDR", ModelVector<RealPos>::getClassTypeSpec(), edrArgRules) );

    ArgumentRules* esArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("getInverseES", ModelVector<RealPos>::getClassTypeSpec(), esArgRules) );

    ArgumentRules* indicesArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("getIndices", ModelVector<Natural>::getClassTypeSpec(), indicesArgRules) );

    ArgumentRules* meanInverseESArgRules = new ArgumentRules();
    meanInverseESArgRules->push_back( std::make_shared<const ArgumentRule>( "characters", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The character alignment from which to compute the mean inverse ES metric.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    meanInverseESArgRules->push_back( std::make_shared<const ArgumentRule>( "stateIndex", Natural::getClassTypeSpec(), "The state index.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, RealPos>>("meanInverseES", this, meanInverseESArgRules) );

    ArgumentRules* nriArgRules = new ArgumentRules();
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "characters", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The character alignment from which to compute the Mean Phylogenetic Distance.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "stateIndex", Natural::getClassTypeSpec(), "The index of the character state.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "site", Natural::getClassTypeSpec(), "The index of the site in the alignment.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "zScore", RlBoolean::getClassTypeSpec(), "Calculate the MPD z-score or the observed MPD?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "useBranchLengths", RlBoolean::getClassTypeSpec(), "Should MPD use branch length or nodal distances?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    nriArgRules->push_back( std::make_shared<const ArgumentRule>( "randomizations", Natural::getClassTypeSpec(),  "How many randomizations should be performed when calculating z-score?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1000) ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, Real>>("calculateMPD", this, nriArgRules) );

    ArgumentRules* ntiArgRules = new ArgumentRules();
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "characters", AbstractHomologousDiscreteCharacterData::getClassTypeSpec(), "The character alignment from which to compute the Mean Nearest Taxon Distance.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "stateIndex", Natural::getClassTypeSpec(), "The index of the character state.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "site", Natural::getClassTypeSpec(), "The index of the site in the alignment.", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1) ) );
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "zScore", RlBoolean::getClassTypeSpec(), "Calculate the MNTD z-score or the observed MNTD?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "useBranchLengths", RlBoolean::getClassTypeSpec(), "Should MNTD use branch length or nodal distances?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(true) ) );
    ntiArgRules->push_back( std::make_shared<const ArgumentRule>( "randomizations", Natural::getClassTypeSpec(),  "How many randomizations should be performed when calculating z-score?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<Natural>(1000) ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, Real>>("calculateMNTD", this, ntiArgRules) );

    ArgumentRules* namesArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("names", ModelVector<RlString>::getClassTypeSpec(), namesArgRules) );

    ArgumentRules* taxaArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("taxa", ModelVector<Taxon>::getClassTypeSpec(), taxaArgRules) );

    ArgumentRules* setBranchLengthArgRules         = new ArgumentRules();
    setBranchLengthArgRules->push_back(        std::make_shared<const ArgumentRule>("index"    , Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    setBranchLengthArgRules->push_back(        std::make_shared<const ArgumentRule>("value"        , RealPos::getClassTypeSpec(), "The new branch length value.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("setBranchLength", RlUtils::Void, setBranchLengthArgRules) );

    ArgumentRules* setTaxonNameArgRules         = new ArgumentRules();
    setTaxonNameArgRules->push_back(        std::make_shared<const ArgumentRule>("current"    , RlString::getClassTypeSpec(), "The old name.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    setTaxonNameArgRules->push_back(        std::make_shared<const ArgumentRule>("new"        , RlString::getClassTypeSpec(), "The new name.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("setTaxonName", RlUtils::Void, setTaxonNameArgRules) );

    ArgumentRules* nodeNameArgRules = new ArgumentRules();
    nodeNameArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("nodeName", RlString::getClassTypeSpec(),  nodeNameArgRules) );

    ArgumentRules* get_node_index_arg_rules = new ArgumentRules();
    get_node_index_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node", Clade::getClassTypeSpec(), "The clade representing this node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("getNodeIndex", Natural::getClassTypeSpec(),  get_node_index_arg_rules) );

    ArgumentRules* tip_index_arg_rules = new ArgumentRules();
    std::vector<TypeSpec> tip_index_arg_types;
    tip_index_arg_types.push_back( RlString::getClassTypeSpec() );
    tip_index_arg_types.push_back( Taxon::getClassTypeSpec() );
    tip_index_arg_rules->push_back( std::make_shared<const ArgumentRule>( "name", tip_index_arg_types, "The name of the tip/taxon.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("tipIndex", Natural::getClassTypeSpec(),  tip_index_arg_rules) );

    ArgumentRules* drop_tip_arg_rules = new ArgumentRules();
    std::vector<TypeSpec> tip_types;
    tip_types.push_back( RlString::getClassTypeSpec() );
    tip_types.push_back( Taxon::getClassTypeSpec() );
    drop_tip_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node", tip_types, "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("dropTip", RlUtils::Void,  drop_tip_arg_rules) );

    ArgumentRules* rescaleArgRules = new ArgumentRules();
    rescaleArgRules->push_back( std::make_shared<const ArgumentRule>( "factor", RealPos::getClassTypeSpec(), "The scaling factor.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("rescale", RlUtils::Void, rescaleArgRules) );

    ArgumentRules* remove_duplicate_taxa_arg_rules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("removeDuplicateTaxa", RlUtils::Void, remove_duplicate_taxa_arg_rules) );

    ArgumentRules* offsetArgRules = new ArgumentRules();
    offsetArgRules->push_back( std::make_shared<const ArgumentRule>( "factor", RealPos::getClassTypeSpec(), "The offset factor.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("offset", RlUtils::Void, offsetArgRules) );

    ArgumentRules* setNegativeConstraint = new ArgumentRules();
    setNegativeConstraint->push_back( std::make_shared<const ArgumentRule>( "flag", RlBoolean::getClassTypeSpec(), "Is the tree a negative constraint?.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("setNegativeConstraint", RlUtils::Void, setNegativeConstraint) );

    ArgumentRules* get_clade_arg_rules = new ArgumentRules();
    std::vector<TypeSpec> clade_types;
    clade_types.push_back( ModelVector<Taxon>::getClassTypeSpec() );
    clade_types.push_back( Clade::getClassTypeSpec() );
    get_clade_arg_rules->push_back( std::make_shared<const ArgumentRule>( "clade", clade_types, "Vector of some of the taxa included in the clade.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("getClade", Clade::getClassTypeSpec(), get_clade_arg_rules) );

    ArgumentRules* renumberNodesArgRules = new ArgumentRules();
    renumberNodesArgRules->push_back( std::make_shared<const ArgumentRule>( "referenceTree", Tree::getClassTypeSpec(), "Tree with identical topology but different node ids.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("renumberNodes", RlUtils::Void, renumberNodesArgRules) );

    ArgumentRules* getRootIndexArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberProcedure>("getRootIndex", Natural::getClassTypeSpec(),  getRootIndexArgRules) );

    ArgumentRules* rerootArgRules = new ArgumentRules();
    std::vector<TypeSpec> outgroup_types;
    outgroup_types.push_back( RlString::getClassTypeSpec() );
    outgroup_types.push_back( Clade::getClassTypeSpec() );
    rerootArgRules->push_back( std::make_shared<const ArgumentRule>( "outgroup", outgroup_types, "The leaf or clade to use as outgroup.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    rerootArgRules->push_back( std::make_shared<const ArgumentRule>( "makeBifurcating", RlBoolean::getClassTypeSpec(), "Do we want a bifurcation at the root?", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("reroot", RlUtils::Void, rerootArgRules) );
    
    ArgumentRules* resolveMultiArgRules = new ArgumentRules();
    resolveMultiArgRules->push_back( std::make_shared<const ArgumentRule>( "resolveRoot", RlBoolean::getClassTypeSpec(), "Do we want a bifurcation at the root as well?", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("resolveMultifurcations", RlUtils::Void, resolveMultiArgRules) );

    ArgumentRules* getDescendantTaxaArgRules = new ArgumentRules();
    getDescendantTaxaArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "the index of the node.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberProcedure>("getDescendantTaxa", ModelVector<Taxon>::getClassTypeSpec(), getDescendantTaxaArgRules) );

    ArgumentRules* suppressOutdegreeOneNodeArgRules = new ArgumentRules();
    suppressOutdegreeOneNodeArgRules->push_back( std::make_shared<const ArgumentRule>( "replace", RlBoolean::getClassTypeSpec(), "Should we replace outdegree-1 nodes with bifurcations plus zero-length branches, or should we remove them altogether?", ArgumentRule::BY_VALUE, ArgumentRule::ANY, std::make_unique<RlBoolean>(false) ) );
    methods.addFunction( std::make_unique<MemberProcedure>("suppressOutdegreeOneNodes", RlUtils::Void, suppressOutdegreeOneNodeArgRules) );

    // member functions
    ArgumentRules* parentArgRules = new ArgumentRules();
    parentArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("parent", this, parentArgRules) );

    ArgumentRules* childArgRules = new ArgumentRules();
    childArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    childArgRules->push_back( std::make_shared<const ArgumentRule>( "index", Natural::getClassTypeSpec(), "The index of the child of this node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, Natural>>("child", this, childArgRules) );

    ArgumentRules* branchLengthArgRules = new ArgumentRules();
    branchLengthArgRules->push_back( std::make_shared<const ArgumentRule>( "node", Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, RealPos>>("branchLength", this, branchLengthArgRules) );

    ArgumentRules* contained_in_clade_arg_rules = new ArgumentRules();
    contained_in_clade_arg_rules->push_back( std::make_shared<const ArgumentRule>( "node" , Natural::getClassTypeSpec(), "The index of the node.", ArgumentRule::BY_CONSTANT_REFERENCE, ArgumentRule::ANY ) );
    contained_in_clade_arg_rules->push_back( std::make_shared<const ArgumentRule>( "clade", Clade::getClassTypeSpec()  , "The embracing clade.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, RlBoolean>>("isContainedInClade", this, contained_in_clade_arg_rules) );

    ArgumentRules* contains_clade_arg_rules = new ArgumentRules();
    contains_clade_arg_rules->push_back( std::make_shared<const ArgumentRule>( "clade", Clade::getClassTypeSpec()  , "The embracing clade.", ArgumentRule::BY_VALUE, ArgumentRule::ANY ) );
    methods.addFunction( std::make_unique<MemberFunction<Tree, RlBoolean>>("containsClade", this, contains_clade_arg_rules) );

    ArgumentRules* treeLengthArgRules = new ArgumentRules();
    methods.addFunction( std::make_unique<MemberFunction<Tree, RealPos>>("treeLength", this, treeLengthArgRules) );


}
