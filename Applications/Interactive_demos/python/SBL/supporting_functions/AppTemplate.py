import os
import panel as pn
import shutil
import time
import subprocess
from datetime import datetime, timedelta

if "SBL_PANEL_PASSWORD" in os.environ :
    import mysql.connector
    import ipaddress

class AppTemplate(pn.template.BootstrapTemplate):
    # Image for tooltips
    helpicon_imgtag = """<img src="ext/info.png" class="helpIcon" border="0">"""

    # Boolean for first error
    firsterr = True

    debug = True

    def __init__(self, **params):

        if 'title' not in params :
            params['title'] = self.application_name()

        super().__init__(**params)

        self.init_time = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
        ## Modal requires container for dynamic layout
        self.modal.append(pn.Column(sizing_mode='stretch_both'))
        ## wdir stand for woking directory
        self.wdir = "results_" + self.init_time
        ## Check/create output directory
        if not os.path.exists(self.wdir): os.mkdir(self.wdir)
        if not os.path.exists(self.wdir + "/input"): os.mkdir(self.wdir + "/input")
        if not os.path.exists(self.wdir + "/output"): os.mkdir(self.wdir + "/output")

        ## Create run button
        self.run_button = pn.widgets.Button(name='Run computation', button_type="success")
        self.run_button.on_click(self._on_run_button_click)

    def application_name(self):
        print("To implement")

    def initDashboard(self):
        self.intro_bar = self.introBar()
        self.run_section = self.runSection()
        self.view_section = self.viewSection()
        self.result_section = self.resultSection()
        self.run_section = self.runSection()

        # Template classes for building the dashboard
        self.sidebar.append(
            pn.Column(
                self.intro_bar,
                self.run_section
            )
        )
        self.main.append(
            pn.Row(
                self.view_section,
                self.result_section
            )
        )

    def dlog(self, *s):
        if self.debug:
            print(*s)

    ## Sidebar: intro -> params -> run buttons
    ### Introduction: figure -> text
    def introBar(self):
        col = pn.Column()
        return col

    ### Parameters: upload -> other params -> secondary functions
    def paramBar(self):
        col = pn.Column()
        return col

    ### Run button: examples -> download -> run -> (hidden) progress bar
    def runParamBar(self):
        col = pn.Column()
        return col

    ## Main: pre-run visualization || results
    ### NGLViewer and/or other visualizations
    def viewSection(self):
        col = pn.Column()
        # Code here
        return col

    def resultSection(self):
        col = pn.Column()
        # Code here
        return col

    ### Introduction -> (hidden) error space -> (intro_figure, figure)*N
    def runSection(self):
        col = pn.Column()
        return col

    def _on_run_button_click(self, event):
        self.run_computation()

    def run_computation(self):
        print("To implement")

    def find_file_in_output_directory(self, fn, throw_err_msg="file not found"):
        cmd = "find " + self.wdir + "/output -type f -name '*" + fn + "*'"
        try:
            return os.popen(cmd).readlines()[0].rstrip()
        except:
            return throw_err_msg

    def display_error(self, header, msg, footer):
        err_msg = header + msg + footer
        self.dlog(err_msg)
        self.modal[0].clear()
        self.modal[0].append(pn.pane.HTML(err_msg))
        self.open_modal()

    def display_runtime_error(self, msg):
        header = '<div class="boxed"><h2 style="color:red"> Runtime error </h2>\n<p>'
        footer = '</p></div>'
        self.display_error(header, msg, footer)

    def display_output_error(self, msg):
        header = '<div class="boxed"><h2 style="color:orange"> Output error </h2>\n<p>'
        footer = '</p></div>'
        self.display_error(header, msg, footer)

    def display_input_error(self, msg):
        header = '<div class="boxed"><h2 style="color:orange"> Input error </h2>\n<p>'
        footer = '</p></div>'
        self.display_error(header, msg, footer)

    def run_core(self, command):
        self.run_button.button_type = "warning"
        self.progress_bar.visible = True
        self.run_button.name = "Running..."

        ## Check executable exists and is visible
        exefn = command[0]
        exe = shutil.which(exefn)
        if not exe:
            self.dlog("Executable not found, exiting")
            return

        # Delete everything from wdir
        delete_cmd = "rm -r " + self.wdir + "/output/*"
        os.system(delete_cmd)

        # Make sure everything is a string
        command = [str(x) for x in command]

        # Run command
        logcmd = open("run.log", "w")
        start_time = time.time()
        return_code = subprocess.call(command, stderr=logcmd)
        elapsed_time_sec = time.time() - start_time
        logcmd.close()

        # Check for errors
        command_failed = False
        errmsg = ""
        if return_code != 0:
            errmsg += "<br>The program has crashed, contact the SBL team. Return code error : " + str(return_code) + ".</br>"
            command_failed = True
        with open("run.log") as f:
            for line in f:
                if not line.strip():
                    continue
                errmsg += line.replace("<|","").replace("|>","").strip()+"<br>\n"
        if errmsg:
            command_failed = True

        if "SBL_PANEL_PASSWORD" in os.environ :
            conn = mysql.connector.connect(
                user='panel',
                password=os.environ["SBL_PANEL_PASSWORD"],
                host='localhost',
                database='sbl'
            )

            self.save_command_core(
                conn,
                pn.state.headers["X-Real-Ip"],
                not command_failed,
                self.application_name(),
                " ".join(command),
                elapsed_time_sec)

        if command_failed:
            self.progress_bar.visible = False
            self.run_button.name = "Run computation"
            self.run_button.button_type = "danger"

            self.display_runtime_error(errmsg)

            return False

        else :
            self.progress_bar.visible = False
            self.run_button.name = "Run Computation"
            self.run_button.button_type = "success"

            # list output files
            ofnames = os.popen( ("ls " + self.wdir + "/output") ).readlines()
            self.dlog("\nAll output files are:",ofnames)

            # find the log file and display log file
            lfname = self.find_file_in_output_directory("log.txt")
            self.dlog("\nLog file is:", lfname)

            return True

    def save_command_core(self, conn, ip_address,success, application, command, elapsed_time):
        cursor = conn.cursor()
        sql = "INSERT INTO commands (datetime, ipv4, success, application, command, elapsed_time) VALUES(%s, %s, %s, %s, %s, %s);"
        val = (datetime.now(), int(ipaddress.ip_address(ip_address)), success, application, command, elapsed_time);
        cursor.execute(sql, val)
        conn.commit()

        return self.save_command(conn, cursor.lastrowid)

    def save_command(self, conn, id):
        print("To implement")
