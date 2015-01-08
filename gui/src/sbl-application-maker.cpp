#include "ui_SBLApplicationMaker.h"
#include "QPushButtonModule.hpp"

#include "QPushButtonModule.moc"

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
  viewer.centralwidget->set_workflow_editor(viewer.textEditWorkflowEditor);
  viewer.centralwidget->set_traits_editor(viewer.textEditTraitsEditor);
  viewer.centralwidget->set_graphics_view(viewer.graphicsView);
  viewer.centralwidget->set_modules_list(viewer.verticalLayout_2);

  //show the main window
  mainWindow->show();

  // Run main loop.
  return application.exec();
}
 
