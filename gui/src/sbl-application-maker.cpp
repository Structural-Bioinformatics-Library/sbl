#include "ui_SBLApplicationMaker.h"
#include "SBL_application_maker_manager.moc"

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

  //set editor for saving text
  viewer.centralwidget->set_module_editor(viewer.textEditModuleEditor);

  //show the main window
  mainWindow->show();

  // Run main loop.
  return application.exec();
}
 
