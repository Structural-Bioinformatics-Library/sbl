#include "MyVerticalScrollBar.moc"
#include "Application_manager_visu.moc"
#include "Energy_landscape_viewer.moc"
//#include "Hasse_diagram_viewer moc"
//#include "ui_MorseSmale.h"

#include "ui_MorseSmaleWithoutHasse.h"

//Command line for testing the visu:

//./visu.exe -f ~/mols_archives/landscapes/experiments_nosvn/grid__data/poly1_3dim_grid_nog_15625samples.enl -I 2 -n nng_g -d euclid -t ibc

int main(int argc, char** argv)
{
  // Read command lines arguments.
  QApplication application(argc, argv);

  //Main window of the application
  QMainWindow* mainWindow = new QMainWindow();

  //Qt4 window.
  Ui::MainWindow viewer;

  //attach the qt4 window to the main window
  viewer.setupUi(mainWindow);

  //run the main application. To be done after the attachment since
  //setupUi creates the visual objects (so centralwidget too)
  viewer.centralwidget->parse_command_line(argc, argv);
  viewer.centralwidget->run_application();

  //show the main window
  mainWindow->show();

  // Run main loop.
  return application.exec();
}
 
