#! /usr/bin/python

# script to dispatch calculations on the machines of the project.
# see the function  run_on_machine for the details

import os
import pdb
import sys
import re

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#configuration options
class Config_options:

    def __init__(self, machine, model, delta, start, itemp, lambda_temp, rgas, nb_samples, fails_min, fails_trans):
        self.machine = machine
        self.model = model
        self.delta = delta
        self.start = start
        self.itemp = itemp
        self.lambda_temp = lambda_temp
        self.rgas = rgas
        self.nb_samples = nb_samples
        self.fails_min = fails_min
        self.fails_trans = fails_trans
        self.gmin = "207 0.5143327235 -3.6863358599 -0.3666923513 0.7964234628 -2.7752957603 -0.6269701496 0.0163739114 -2.2223825440 -0.4069841961 0.3259737236 -1.3339097406 -0.7037809670 -0.4468022577 -0.7681133155 -0.4772282154 -0.1488599165 0.1240100191 -0.7715241947 -0.9234642222 0.6883476422 -0.5368158405 -0.6486141180 1.5865516850 -0.8537711319 -1.4580888849 2.1091547773 -0.6177448820 -1.4628051321 3.0059250503 -1.0586226186 -2.4072647531 3.3521205629 -1.0030113762 -2.6738495852 3.4500474331 -0.0373441748 -2.9045955646 2.5321667254 0.2946943684 -2.0517176314 1.9945200289 0.2815215039 -2.3577436759 1.0762280082 0.5196355075 -1.5279306832 0.5341373679 0.3863800318 -1.8489541720 -0.3870969105 0.6029241041 -1.0401777422 -0.9507617949 0.4423247213 -1.3722249041 -1.8667098532 0.6725443690 -0.5705046938 -2.4343938414 0.5069645416 -0.8899860188 -3.3526531049 0.7644065210 -0.2940427977 -3.6243349527 1.5217419512 0.6048412853 -3.6028159183 1.0916808112 0.4747517700 -2.8682354527 0.4176184190 0.3528889002 -2.0588346739 0.9736107697 0.0135109527 -1.3924379542 0.3346010921 -0.1006042311 -0.5968023943 0.9015629895 -0.4731254189 0.0588684908 0.2690697239 -0.5770908939 0.8608903643 0.8325710937 -0.9378845280 1.5178219117 0.1973458053 -1.0747794481 2.2636813406 0.8011044061 -1.4415669497 2.9524166331 0.2057068083 -1.6362274161 3.7055541366 0.8355967574 -0.9355743194 3.5979729041 1.5360322383 -0.0914721855 3.5923191245 1.0064114136 0.3934822549 2.7498099608 1.2417290893 0.0131035505 1.9333026915 0.7629560339 0.6753648310 1.2925214103 1.1672206144 0.4600040549 0.3971736960 0.7774907387 1.1527414742 -0.1656485165 1.2341831212 0.9522680447 -1.0681233921 0.8506232363 1.6334996265 -1.6337607822 1.3203569268 1.4221043434 -2.5254654267 0.9283703523 2.0611850755 -3.1263443862 1.4308362852 2.7886872474 -3.3911522705 0.7934955801 2.2714015307 -3.8978534249 0.1102686535 1.4385266823 -3.3495454826 0.1292805986 1.7390925945 -2.4500801789 -0.1374060850 0.9482955966 -1.9041049185 0.0527190609 1.2554382989 -1.0109044137 -0.2178035725 0.4801997163 -0.4440767973 -0.0143567647 0.7811377119 0.4514780112 -0.2853450546 -0.0050644882 1.0029682865 -0.0827855127 0.2834358814 1.8992440927 -0.3256081420 -0.4840991244 2.4938092653 -0.1506328029 -0.0038235780 3.3713086370 -0.2961839845 -0.6561174884 4.1020874457 -0.4844167833 -0.8178787657 4.0416188333 -1.4689116265 -0.1674141397 3.3654019470 -1.8289870493 -0.2162629681 2.5281865504 -1.2623422639 0.3982668547 1.8985703765 -1.7351101004 0.3254870770 1.0854666758 -1.1515993333 0.8938149801 0.4353392381 -1.6586198897 0.8210196104 -0.3793521362 -1.0807015321 1.3660746663 -1.0352650943 -1.6050025446 1.2916348772 -1.8457517901 -1.0240784278 1.8101141699 -2.5234002934 -1.5541112607 1.7008444200 -3.3149750014 -0.9565897759 2.1902907958 -4.0641029472 -1.4144976346"
        # a saddle close to gmin(maybe to close)
        #self.rand = "207 0.522166 -3.69848 -0.362447 0.866261 -2.78893 -0.609463 0.0196261 -2.2605 -0.417426 0.31057 -1.35697 -0.709033 -0.464728 -0.765841 -0.487275 -0.14551 0.111281 -0.751401 -0.925952 0.676745 -0.560531 -0.686372 1.5779 -0.822949 -1.50877 2.10675 -0.637015 -1.45224 3.02918 -1.06149 -2.41192 3.40038 -0.982886 -2.66357 3.46651 -0.0166589 -2.8879 2.56138 0.303062 -2.03941 1.98302 0.322032 -2.37681 1.0442 0.503093 -1.5227 0.509384 0.405513 -1.86542 -0.414514 0.587436 -1.01576 -0.945282 0.443763 -1.38978 -1.83049 0.656041 -0.546965 -2.42413 0.510519 -0.932385 -3.33895 0.800023 -0.329782 -3.60818 1.54147 0.591316 -3.60842 1.06637 0.495785 -2.85421 0.430253 0.372784 -2.06253 0.989809 0.0170154 -1.38119 0.333366 -0.104125 -0.574777 0.910612 -0.492439 0.0459678 0.256866 -0.560941 0.861357 0.854064 -0.974897 1.51208 0.189396 -1.04265 2.26714 0.816808 -1.45682 2.93114 0.247652 -1.61533 3.69232 0.80511 -0.904514 3.61384 1.52588 -0.0944229 3.61152 0.993452 0.391593 2.76005 1.23236 0.0437235 1.88811 0.735619 0.668725 1.32495 1.18444 0.434152 0.402577 0.781733 1.18531 -0.151734 1.21312 0.953234 -1.08666 0.851727 1.67798 -1.6255 1.31581 1.42772 -2.5462 0.957446 2.03565 -3.06763 1.45065 2.78311 -3.37551 0.775708 2.2662 -3.88529 0.109022 1.41634 -3.33937 0.149735 1.74167 -2.47522 -0.119939 0.922119 -1.91158 0.0809968 1.25848 -1.00558 -0.220958 0.502766 -0.449592 -0.0132564 0.80854 0.429367 -0.257381 -0.0138871 1.00911 -0.0875113 0.275852 1.92943 -0.30931 -0.473749 2.49278 -0.112013 0.01011 3.41999 -0.261681 -0.658951 4.10967 -0.487969 -0.809616 4.04335 -1.47621 -0.165541 3.37766 -1.84186 -0.182435 2.5245 -1.25059 0.43162 1.90996 -1.70019 0.337949 1.10366 -1.15598 0.897762 0.47247 -1.63712 0.8199 -0.397805 -1.07711 1.37212 -1.02077 -1.60839 1.30374 -1.82026 -1.02952 1.80738 -2.53862 -1.52558 1.73964 -3.27403 -0.950811 2.2147 -4.07764 -1.40149"
        self.psaddle = " 207 0.545719 -3.69544 -0.306341 0.767878 -2.77178 -0.61626 0.1258 -2.09873 -0.339547 0.283516 -1.33159 -0.794892 -0.401514 -0.745471 -0.458552 -0.129494 0.129686 -0.814649 -0.863188 0.621332 -0.4347 -0.580591 1.58089 -0.834126 -1.57356 2.09199 -0.60819 -1.42709 2.96114 -1.02803 -2.4064 3.27796 -0.925093 -2.68594 3.46605 -0.0282332 -2.85381 2.53193 0.373445 -2.04181 1.99468 0.364778 -2.36024 1.09202 0.63017 -1.55341 0.521529 0.497898 -1.80063 -0.452655 0.631566 -1.0349 -0.977986 0.484177 -1.43142 -1.95751 0.735912 -0.493433 -2.47085 0.505167 -0.886187 -3.25252 0.779709 -0.267775 -3.62414 1.51179 0.55346 -3.57195 1.06919 0.491161 -2.90661 0.355395 0.370777 -2.09341 0.994997 0.0304449 -1.42179 0.271052 -0.107644 -0.5087 0.971594 -0.501032 0.0800366 0.349539 -0.639536 0.709779 0.85865 -0.919387 1.50073 0.272477 -0.973326 2.19223 0.864306 -1.46207 2.9133 0.23419 -1.65257 3.64406 0.977885 -0.92574 3.57723 1.63103 -0.0814894 3.59027 0.997535 0.416913 2.73152 1.35263 0.0490085 1.93351 0.838893 0.561964 1.25596 1.26379 0.418492 0.367455 0.838831 1.09543 -0.106107 1.32779 0.990735 -1.02717 0.817921 1.66255 -1.67227 1.35803 1.41274 -2.48029 0.926347 2.12804 -3.04979 1.50778 2.79161 -3.27568 0.837471 2.20414 -3.77496 0.0178282 1.29369 -3.34288 0.186835 1.76646 -2.40069 -0.082239 0.957676 -1.81503 0.113592 1.26747 -1.09558 -0.0813007 0.513753 -0.447227 -0.00809265 0.7947 0.464863 -0.214726 -0.0478444 0.978258 -0.0672463 0.271963 1.84442 -0.379509 -0.405815 2.36478 -0.129753 -0.0210875 3.41717 -0.231919 -0.636763 4.0094 -0.536144 -0.874382 3.90908 -1.55527 -0.20128 3.41329 -1.73818 -0.12223 2.47522 -1.23639 0.370127 1.90815 -1.68741 0.240816 1.07939 -1.06442 0.828588 0.52268 -1.53754 0.749875 -0.388057 -0.985489 1.37537 -0.974277 -1.51459 1.17196 -1.70833 -0.989244 1.72353 -2.43508 -1.44511 1.73323 -3.17876 -0.859397 2.25468 -4.05125 -1.31206"
        self.rand = "207 0.254544 -0.0543899 0.116326 -0.185545 -0.0042793 1.00997 -0.296087 0.972496 1.14595 -0.740161 1.05025 2.03045 -0.801675 2.03434 2.08622 0.166155 2.22686 2.07777 0.243317 3.211 2.07428 1.22642 3.21706 2.04816 1.35378 2.70659 1.20196 2.34342 2.62738 1.10835 2.64925 3.56557 1.24781 3.62732 3.49805 1.42153 3.81355 4.30275 1.98286 4.8028 4.28388 2.11328 5.16941 4.44437 1.20078 6.15482 4.42968 1.34191 6.35859 5.19049 1.95637 6.07307 6.01685 1.47026 6.60478 6.06262 0.62683 7.54939 6.05675 0.942342 7.6844 6.85558 1.5297 7.30808 7.65553 1.05946 6.32771 7.65075 1.28557 6.28713 7.58386 2.28761 5.97169 8.47275 2.61844 6.72309 9.00529 2.2712 7.48063 8.64387 2.79602 8.23666 9.01015 2.27287 9.05252 8.69584 2.73905 9.23591 9.4502 3.35328 8.50314 9.48592 4.01827 8.76578 10.3084 4.52215 9.64524 10.1149 4.96851 10.2022 9.66369 4.26994 11.155 9.7195 4.57053 11.269 9.17484 5.39947 10.5654 9.43367 6.0633 10.9072 8.96127 6.86625 11.723 9.53209 6.97035 12.3084 9.14604 7.67884 13.0498 9.80684 7.71373 13.713 9.43168 8.35467 14.3971 10.1476 8.42571 14.8042 10.3003 7.52853 15.624 10.8491 7.73129 15.5391 11.6468 7.16414 16.4421 11.8193 6.7418 16.1118 12.4848 6.07255 15.8655 13.144 6.75344 15.314 13.8319 6.33067 15.4274 14.308 7.18045 15.0736 13.6247 7.78554 15.5364 14.0427 8.5808 15.3366 13.6496 9.46051 15.6363 12.7317 9.66938 15.41 12.6517 10.6696 15.4864 11.7574 11.0651 15.6226 11.9186 12.0647 15.0395 11.315 12.6173 15.5423 11.1233 13.4911 15.0261 10.4577 14.0572 15.6942 10.277 14.7887 15.415 9.53813 15.3741 14.873 9.82247 16.1822 14.7777 8.95614 16.7174 14.3433 9.16737 17.6039 14.2536 8.29923 18.1045 13.8237 8.53821 18.9717 13.6542 7.68208 19.4808"

        self.str_lambda_temp = "%s" % self.lambda_temp
        self.str_lambda_temp = re.sub("\.",'_', self.str_lambda_temp)
        
        self.str_delta = "%s" % self.delta
        self.str_delta = re.sub("\.",'_', self.str_delta)

        self.prefix = "%s_%ssamples_delta_%s_lambda_%s_start_%s" % (self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.start)

    def dump_config_file(self):

        ofname = "config_%s_%s_%ssamples_delta_%s_lamdba_%s_start_%s.txt" % (self.machine,self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.start)
        fp = open(ofname, "w")
        fp.write("nb_samples %s\n" % self.nb_samples)
        fp.write("prefix %s\n" % self.prefix)
        fp.write("Rgas %s\n" % self.rgas)
        fp.write("FailsMin %s\n" % self.fails_min)
        fp.write("FailsTrans %s\n" % self.fails_trans)
        fp.write("LambdaTmf %s\n" % self.lambda_temp)
        fp.write("Delta %s\n" % self.delta)
        fp.write("TempInit %s\n" % self.itemp)
        if self.start == "gmin":
            fp.write("InitPoint %s\n" % self.gmin)
        elif self.start == "psaddle":
            fp.write("InitPoint %s\n" % self.psaddle)    
        elif self.start == "rand97":
            fp.write("InitPoint %s\n" % self.psaddle) 
        fp.close()
        return ofname

# list of target machines
#machines = ["ascot"]
#machines = ["cabestan""prussik""didgeridoo"]
machines = ["prussik", "ascot", "cabestan", "windsor", "pecheur","machard", "didgeridoo"]

# this function creates a command-line such as <fab -H prussik.inria.fr tree_into_tmp>
# NB the function tree_into_tmp is a python function contained within fabfile.py,
# a file which must be contained in the calling directory

# 1. copy files there
# 2. run job
# 3. move back files

#deltas = [0.5, 0.05]
deltas = [0.05, 0.5, 1]
#deltas = [1]
#starts = ["gmin", "rand97", "psaddle"]
starts = ["rand97"]

model = ["bln69"]
lambda_temps =  [1.001, 1.0001]
itemp = [1]
rgas = [1]
#nb_samples = [10000, 20000, 50000, 100000]1.001, 
nb_samples = [50000]
fails_min = [10]
fails_trans = [100]

# NB: for each run.
#0. we copy the executable on the target machine
#1. we recreate the fabfile containing the command to  be launched on the 
#remote machine.   this command is called run_hostname, e.g. run_ascot
#2. we copy the config file on the target machine
#3. we lauch the job

# todo: change cmd_on_remote
# todo: copy the correct config file on the target machine
def run_on_machine(machine, delta, start, lambda_temp, nb_samples):
    # copy static exe onto the target machine
    cmd = "scp %s/trrt-sampler-BLN.exe  %s:/tmp" % (getenv_or_die("HOME"), machine)
    os.system(cmd)

    fp_fab = open("fabfile.py", "a")
            
    # prepare the config file on one target machine
    config_opt = Config_options(machine, model[0], delta, start, itemp[0], lambda_temp, rgas[0], nb_samples, fails_min[0], fails_trans[0])
    machine_run_spec_fname = config_opt.dump_config_file()
    print machine_run_spec_fname

    # copy config file onto the target machin
    cmd = "scp %s %s:/tmp" % (machine_run_spec_fname,machine)
    os.system(cmd)

   # retval = os.getcwd()
   # print "Current working directory %s" % retval

    # prepare a specific fabfile for that machine: function name is 
    cmd_on_remote = "./trrt-sampler-BLN.exe -f %s -n nnq_l -e g -t 4" %(machine_run_spec_fname)
    print cmd_on_remote

    func_name = "run_%s" % machine

    cmd_fabric = "from fabric.api import run\n"
    cmd_fabric += "from fabric.context_managers import cd\n\n"
    cmd_fabric += "def %s():\n \twith cd(\"/tmp\"):\n \t\trun(\"pwd\")\n\n" % (func_name)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd_on_remote)

    # generate prefix/{raw-data,stats-trrt,stats-tomato}
    # the dirs
  #  cmd ="mkdir -p /tmp/%s/raw-data" % config_opt.prefix
    cmd ="mkdir -p %s/raw-data" % config_opt.prefix
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    print cmd

   # cmd ="mkdir -p /tmp/%s/stats-trrt" % config_opt.prefix
    cmd ="mkdir -p %s/stats-trrt" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

    #cmd ="mkdir -p /tmp/%s/stats-tomato" % config_opt.prefix
    cmd ="mkdir -p %s/stats-tomato" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    # move the generated files into the dirs
    cmd ="mkdir -p %s/stats-tomato" % config_opt.prefix

   # cmd = "mv %s* /tmp/%s/raw-data/" % (config_opt.prefix, config_opt.prefix)
    
    cmd = "mv %s_* %s/raw-data/" % (config_opt.prefix, config_opt.prefix)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

   # cmd = "mv stats* /tmp/%s/stats-trrt/" % config_opt.prefix
    cmd = "mv stats* %s/stats-trrt/" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    
   # cmd = "mv tomato* /tmp/%s/stats-tomato/" % config_opt.prefix
    cmd = "mv tomato* %s/stats-tomato/" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    # move the results into mols_archives
    
    cmd ="mv %s ~/mols_archives/landscapes/bln_sampler/" % config_opt.prefix
    cmd_fabric +="\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    fp_fab.write(cmd_fabric)
    fp_fab.close()

    # copy back the results
 #   cmd_copy_back = "rcp -r %s:/tmp/prefix /proj/abs/tempdata/croth/mols_archives/landscapes/bln" % (machine)

def run_on_targets():

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  #  print deltas
  #  print starts
  #  print nb_samples
    print lambda_temps
    for d in deltas:
        for start in starts:
            for nb in nb_samples:
                for lambda_temp in lambda_temps:

                    run_on_machine(machines[ctr], d, start, lambda_temp, nb)
                    cmd += "fab -H %s  run_%s &\n" % (machines[ctr], machines[ctr])

                    # next machine    
                    ctr = ctr + 1
                    if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                        print "Machine list exhausted. exiting...\n"
    print cmd
    os.system(cmd)
    return


#     # list of targets
#     targets = "%s" % machines[0]
#     for m in range(1, len(machines)):
#         targets += ",%s" % machines[m]
#     cmd = "fab -H %s  tree_into_tmp" % targets
#     print cmd
#     os.system(cmd)

run_on_targets()
