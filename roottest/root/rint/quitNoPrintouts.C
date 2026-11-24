// With `write = true`, create the file that the test passes on the command line.
void quitNoPrintouts(bool write = false)
{
   if (write) {
      TFile f("quitNoPrintouts.root", "RECREATE");
      return;
   }
   std::cout << "open files: " << gROOT->GetListOfFiles()->GetSize() << std::endl;
}
