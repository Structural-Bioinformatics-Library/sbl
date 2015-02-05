#include "ui_Workflow_builder.h"

#include "Graphics_workflow_view.moc"
#include "Workflow_builder_modules_manager.moc"
#include "Workflow_builder_loaders_manager.moc"
#include "Workflow_builder_manager.moc"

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

  viewer.centralwidget->initialize_widgets(viewer);

  // Run main loop.
  return application.exec();
}
 
