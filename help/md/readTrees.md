## name
readTrees
## title
Function to read in trees.
## description
Reads trees from a file containing trees (Nexus, Phylip or Newick accepted), or from a string containing Newick representations of trees.
## details
Supply a path with `file` or a Newick string with `text`. To read a directory recursively, end its
path with a slash, as in `readTrees("trees/")`. An empty directory yields an empty vector.
## authors
Bastien Boussau
## see_also
write
readBranchLengthTrees
readCharacterData
readCharacterDataDelimited
readContinuousCharacterData
readDiscreteCharacterData
readDataDelimitedFile
readCharacterData
## example
	trees=readTrees(text="(a,(b,c));\n(d:0.1,(e:0.1,f:0.1):0.1);")
	print(trees)
	
## references
