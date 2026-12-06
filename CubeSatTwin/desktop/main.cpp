#include <QApplication>
#include <QWidget>
#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QPushButton>
#include <QComboBox>
#include <QLabel>
#include <QTableWidget>
#include <QHeaderView>
#include <QFileDialog>
#include <QSerialPort>
#include <QSerialPortInfo>
#include <QTimer>
#include <QElapsedTimer>
#include <QSurfaceFormat>
#include <QFile>
#include <QMessageBox>
#include <QByteArray>
#include <QVTKOpenGLNativeWidget.h>
#include <vtkGenericOpenGLRenderWindow.h>
#include <vtkRenderer.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkInteractorStyleTrackballCamera.h>
#include <vtkSTLReader.h>
#include <vtkPolyDataMapper.h>
#include <vtkPolyData.h>
#include <vtkActor.h>
#include <vtkProperty.h>
#include <vtkSphereSource.h>
#include <vtkCubeSource.h>
#include <vtkSmartPointer.h>
#include <array>
#include <algorithm>
#include <cmath>

int main(int argc,char **argv) {
    QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());
    QApplication app(argc,argv);
    QWidget window; window.setWindowTitle("CubeSat SHM | Live sensor validation");
    auto *layout=new QVBoxLayout(&window);
    auto *bar=new QHBoxLayout; layout->addLayout(bar);
    auto *ports=new QComboBox; ports->setEditable(true); bar->addWidget(ports);
    auto *refresh=new QPushButton("Refresh ports"); bar->addWidget(refresh);
    auto *connectButton=new QPushButton("Connect"); bar->addWidget(connectButton);
    auto *load=new QPushButton("Load STL"); bar->addWidget(load);
    auto *mapping=new QPushButton("Load sensor XYZ CSV"); bar->addWidget(mapping);
    auto *status=new QLabel("Disconnected"); layout->addWidget(status);
    auto *view=new QVTKOpenGLNativeWidget; layout->addWidget(view,3);
    auto rw=vtkSmartPointer<vtkGenericOpenGLRenderWindow>::New(); view->setRenderWindow(rw);
    auto renderer=vtkSmartPointer<vtkRenderer>::New(); rw->AddRenderer(renderer);
    renderer->SetBackground(0.09,0.13,0.18);
    auto style=vtkSmartPointer<vtkInteractorStyleTrackballCamera>::New(); view->interactor()->SetInteractorStyle(style);
    auto modelMapper=vtkSmartPointer<vtkPolyDataMapper>::New();
    auto model=vtkSmartPointer<vtkActor>::New(); model->SetMapper(modelMapper); model->GetProperty()->SetColor(.65,.7,.76); renderer->AddActor(model);
    auto cube=vtkSmartPointer<vtkCubeSource>::New(); cube->SetXLength(100); cube->SetYLength(100); cube->SetZLength(210); modelMapper->SetInputConnection(cube->GetOutputPort());
    model->GetProperty()->SetOpacity(.25);
    auto *table=new QTableWidget(14,6); table->setHorizontalHeaderLabels({"Sensor","Raw","Baseline","Corrected","Status","Time (ms)"});
    table->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch); layout->addWidget(table,2);
    table->setEditTriggers(QAbstractItemView::NoEditTriggers);
    std::array<vtkSmartPointer<vtkActor>,14> markers;
    std::array<qint64,14> last; last.fill(-1);
    std::array<bool,14> mapped{};
    auto set=[&](int r,int c,const QString &v){table->item(r,c)->setText(v);};
    for(int i=0;i<14;i++) {
        for(int j=0;j<6;j++) table->setItem(i,j,new QTableWidgetItem("--"));
        set(i,0,QString("S%1").arg(i+1,2,10,QChar('0'))); set(i,4,"Not seen");
        auto sphere=vtkSmartPointer<vtkSphereSource>::New(); sphere->SetRadius(3); sphere->SetThetaResolution(16); sphere->SetPhiResolution(16);
        auto mapper=vtkSmartPointer<vtkPolyDataMapper>::New(); mapper->SetInputConnection(sphere->GetOutputPort());
        markers[i]=vtkSmartPointer<vtkActor>::New(); markers[i]->SetMapper(mapper); markers[i]->GetProperty()->SetColor(.5,.5,.5); markers[i]->SetVisibility(false); renderer->AddActor(markers[i]);
    }
    markers[0]->SetPosition(50,50,0); markers[0]->SetVisibility(true); mapped[0]=true;
    renderer->ResetCamera();
    auto *note=new QLabel("Placeholder box / S01 position until STL and actual XYZ mapping are loaded. Colours: blue negative, green near zero, red positive, orange saturation, grey unavailable. Counts, not stress."); note->setWordWrap(true); layout->addWidget(note);
    QSerialPort serial; QByteArray buffer; QElapsedTimer clock; clock.start();
    auto scan=[&](){ports->clear(); for(const auto &p:QSerialPortInfo::availablePorts()) ports->addItem(p.portName()); if(ports->findText("COM7")>=0) ports->setCurrentText("COM7");};
    scan(); QObject::connect(refresh,&QPushButton::clicked,&window,scan);
    auto clear=[&](){buffer.clear();last.fill(-1);for(int i=0;i<14;i++){for(int j=1;j<6;j++)set(i,j,"--");set(i,4,"Not seen");markers[i]->GetProperty()->SetColor(.5,.5,.5);}view->update();};
    QObject::connect(connectButton,&QPushButton::clicked,&window,[&](){
        if(serial.isOpen()){serial.close();clear();status->setText("Disconnected");connectButton->setText("Connect");return;}
        clear();serial.setPortName(ports->currentText());serial.setBaudRate(115200);serial.setDataBits(QSerialPort::Data8);serial.setParity(QSerialPort::NoParity);serial.setStopBits(QSerialPort::OneStop);serial.setFlowControl(QSerialPort::NoFlowControl);
        if(!serial.open(QIODevice::ReadOnly)){status->setText(serial.errorString());return;}connectButton->setText("Disconnect");status->setText("Connected; reset STM32 unloaded to tare");
    });
    QObject::connect(&serial,&QSerialPort::errorOccurred,&window,[&](QSerialPort::SerialPortError e){if(e==QSerialPort::ResourceError){status->setText(serial.errorString());serial.close();clear();connectButton->setText("Connect");}});
    QObject::connect(&serial,&QSerialPort::readyRead,&window,[&](){
        buffer+=serial.readAll();
        while(buffer.contains('\n')) {
            auto end=buffer.indexOf('\n');auto line=buffer.left(end).trimmed();buffer.remove(0,end+1);auto p=line.split(',');
            if(p.size()!=8||p[0]!="D")continue;
            bool good=true,ok=false; auto frame=p[1].toUInt(&ok);good &= ok; auto t=p[2].toUInt(&ok);good &= ok; int i=p[3].toInt(&ok)-1;good &= ok;
            auto raw=p[4].toInt(&ok);good &= ok;auto base=p[5].toInt(&ok);good &= ok;auto net=p[6].toInt(&ok);good &= ok;
            auto s=p[7];if(!good||i<0||i>=14||(s!="OK"&&s!="TARE"&&s!="SAT"&&s!="TIMEOUT"))continue;
            last[i]=clock.elapsed();set(i,1,s=="TIMEOUT"?QString("--"):QString::number(raw));set(i,2,s=="TARE"?QString("--"):QString::number(base));set(i,3,s=="OK"?QString::number(net):QString("--"));set(i,4,QString::fromLatin1(s));set(i,5,QString::number(t));
            if(s=="OK") {double a=std::min(1.0,std::abs(double(net))/500000.0); if(net>=0)markers[i]->GetProperty()->SetColor(.15+.8*a,.75*(1-a)+.15,.25*(1-a));else markers[i]->GetProperty()->SetColor(.15,.75*(1-a)+.15,.25+.7*a);}
            else if(s=="SAT")markers[i]->GetProperty()->SetColor(1,.55,.05);else markers[i]->GetProperty()->SetColor(.5,.5,.5);
            status->setText(QString("Receiving | Frame %1 | 115200 baud").arg(frame));
        }
        if(buffer.size()>4096)buffer.clear();
        view->update();
    });
    QTimer watchdog; QObject::connect(&watchdog,&QTimer::timeout,&window,[&](){bool changed=false;for(int i=0;i<14;i++)if(last[i]>=0&&clock.elapsed()-last[i]>750&&table->item(i,4)->text()!="STALE"){set(i,4,"STALE");set(i,3,"--");markers[i]->GetProperty()->SetColor(.5,.5,.5);changed=true;}if(changed)view->update();});watchdog.start(100);
    QObject::connect(load,&QPushButton::clicked,&window,[&](){auto path=QFileDialog::getOpenFileName(&window,"Load physical model",{},"STL (*.stl)");if(path.isEmpty())return;auto reader=vtkSmartPointer<vtkSTLReader>::New();reader->SetFileName(path.toUtf8().constData());reader->Update();if(reader->GetOutput()->GetNumberOfPoints()==0){QMessageBox::warning(&window,"STL","No geometry loaded");return;}modelMapper->SetInputConnection(reader->GetOutputPort());model->GetProperty()->SetOpacity(1);for(auto &m:markers)m->SetVisibility(false);mapped.fill(false);note->setText("STL loaded. Load actual sensor XYZ CSV in STL units to display markers. Counts, not stress.");renderer->ResetCamera();rw->Render();});
    QObject::connect(mapping,&QPushButton::clicked,&window,[&](){auto path=QFileDialog::getOpenFileName(&window,"Sensor coordinates",{},"CSV (*.csv)");if(path.isEmpty())return;QFile f(path);if(!f.open(QIODevice::ReadOnly))return;for(auto &m:markers)m->SetVisibility(false);mapped.fill(false);int n=0;while(!f.atEnd()){auto p=f.readLine().trimmed().split(',');if(p.size()!=4)continue;bool a,b,c,d;int i=p[0].toInt(&a)-1;double x=p[1].toDouble(&b),y=p[2].toDouble(&c),z=p[3].toDouble(&d);if(a&&b&&c&&d&&i>=0&&i<14&&std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z)){markers[i]->SetPosition(x,y,z);markers[i]->SetVisibility(true);if(!mapped[i])n++;mapped[i]=true;}}note->setText(QString("%1 mapped sensors. Coordinates supplied by user; counts, not stress. Marker radius = 3 STL units.").arg(n));rw->Render();});
    window.resize(1100,850);window.show();return app.exec();
}
