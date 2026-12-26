## Example for using BrauerFactory:

Read("src/Utils/Arithmetic.g");
Read("src/Trees/BrauerTrees.g");
Read("src/Trees/MullerTreeFactory.g");
Read("src/Utils/Export.g");
Read("src/BrauerFactory.g");

mullerTrees14mod11 := GenerateMullerTrees(14, 11);

mod11 := SpinAltBrauerTable(14, 11);;