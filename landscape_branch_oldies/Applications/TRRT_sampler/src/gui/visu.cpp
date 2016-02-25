#include "MyVerticalScrollBar.moc"
#include "TRRT_sampler_viewer.moc"

#include "ui_TRRT_sampler_interface.h"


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

  //show the main window
  mainWindow->show();

  // Run main loop.
  return application.exec();
}
 
