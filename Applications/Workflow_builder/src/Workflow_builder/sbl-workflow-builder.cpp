#include "ui_Workflow_builder.h"

#include "Workflow_builder_modules_manager.moc"
#include "Workflow_builder_loaders_manager.moc"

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

  viewer.dockWidget_Modules->initialize_widgets(viewer);
  viewer.dockWidget_Loaders->initialize_widgets(viewer);

  // Run main loop.
  return application.exec();
}
 
