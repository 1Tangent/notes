---
echoink_pdf_job: 8f1a6fae-f4ae-4910-a098-91ca6049ab3b
source_type: extracted_pdf
source_language: "未确定"
---

# Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments

源文件：Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments.pdf

提取引擎：local；页码来自解析引擎。原 PDF：[Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments.pdf](<readings/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-f4ae-4910-a098-91ca6049ab3b.pdf>)

> 本地提取保留分页文字和页面图像；复杂表格、公式请对照页面图像，扫描页请改用增强解析。

## 第 1 页

Rotor-Failure-Aware

Quadrotors Flight in Unknown

Environments

XIAOBIN ZHOU

MIAO WANG

Nanjing University, Suzhou, China

CHENGAO LI

Hong Kong Polytechnic University Hong Kong

CAN CUI

RUIBIN ZHANG

Zhejiang University, Hangzhou, China

YONGCHAO WANG

Beihang University, Beijing, China

CHAO XU

FEI GAO

Zhejiang University, Hangzhou, China

Rotor failures in quadrotors may result in high-speed rotation

and vibration due to rotor imbalance, which introduces significant

Received 26 May 2025; revised 3 October 2025 and 27 December 2025;

accepted 7 February 2026. Date of publication 12 February 2026; date of

current version 20 April 2026.

DOI. No. 10.1109/TAES.2026.3664067

Refereeing of this contribution was handled by L. R. Garcia Carrillo.

This work was supported in part by the National Natural Science Founda-

tion of China under Grant 62303412 and Grant 62403419, in part by the

State Key Laboratory of Advanced Rail Autonomous Operation, Beijing

Jiaotong University under Project RAO2026K09, and in part by the Natural

Science Foundation of Zhejiang Province (Huzhou City) under Grant

2023YZ01.

Authors’ addresses: Xiaobin Zhou and Miao Wang are with the School of

Robotics and Automation, Nanjing University, Suzhou 215163, China, E-

mail: (xbzhou_zju@zju.edu.cn; wmubuntu1991@gmail.com); Chengao

Li is with the Department of Aeronautical and Aviation Engineering, The

Hong Kong Polytechnic University, Hong Kong, SAR, China, E-mail:

(cheng-ao.li@connect.polyu.hk); Can Cui, Ruibin Zhang, Chao Xu, and

Fei Gao are with the Institute of Cyber-Systems and Control, College of

Control Science and Engineering, Zhejiang University, Hangzhou 310027,

China,   E-mail:   (cuican1990@zju.edu.cn;   ruibin_zhang@zju.edu.cn;

cxu@zju.edu.cn; fgaoaa@zju.edu.cn); Yongchao Wang is with the School

of Aeronautic Science and Engineering, Beihang University, Beijing,

100191, China, E-mail: (wangyongchao@buaa.edu.cn).   (Xiaobin Zhou

and Miao Wang contributed equally to this work.) (Corresponding author:

Fei Gao.)

0018-9251 © 2026 IEEE

challenges for autonomous flight in unknown environments. The main-

stream approaches against rotor failures rely on fault-tolerant control

(FTC) and predefined trajectory tracking. To the best of authors’

knowledge, online failure detection and diagnosis (FDD), trajectory

planning, and FTC of the postfailure quadrotors in unknown and com-

plex environments have not yet been achieved. This article presents a

rotor-failure-aware quadrotor navigation system designed to mitigate

the impacts of rotor imbalance. First, a composite FDD-based non-

linear model predictive controller, incorporating motor dynamics, is

designed to ensure fast failure detection and flight stability. Second, a

rotor-failure-aware planner is designed to leverage FDD results and

spatial–temporal joint optimization, while a light detection and rang-

ing (LiDAR)-based quadrotor platform with four anti-torque plates

is designed to enable reliable perception under high-speed rotation.

Lastly, extensive benchmarks against state-of-the-art methods high-

light the superior performance of the proposed approach in addressing

rotor failures, including propeller unloading and motor stoppage. The

experimental results demonstrate, for the first time, that our approach

enables autonomous quadrotor flight with rotor failures in challenging

environments, including cluttered rooms and unknown forests.

NOMENCLATURE

F B ,   F w   Quadrotor frame and world frame.

x w ,   y w ,   z w   ∈   R
3
Unit vectors of the world frame.

x B ,   y B ,   z B   ∈   R
3
Unit   vectors   of   the   quadrotor

frame.

η ,   v   ∈   R
3
Position and linear velocity of the

quadrotor.

w B   =   [ p ,   q ,   r ]
T
∈   R
3
Angular velocity of the quadrotor.

α B   ∈   R
3
Angular   acceleration   of   the

quadrotor.

R   ∈   SO (3)   Rotation matrix of the quadrotor.

D   ∈   R
3 × 3
Rotor-drag coefficients.

τ   ∈   R
3
,   T   ∈   R   Torque   and   total   thrust   of   the

quadrotor.

m 0   ∈   R ,   g   ∈   R
3
Mass of the quadrotor and gravity

vector.

t   ∈   R
4
Thrust vector of the quadrotor.

I v   ∈   R
3 × 3
Inertia matrix of the quadrotor.

k   d ,ψ   ∈   R   Aerodynamic yaw damping coeffi-

cient.

k   n   ∈   R   Thrust coefficient.

k t   ∈   R   Yyaw torque coefficient.

w i   ∈   R   Rotation speed of the motor.

u i   ∈   R   Command input of the rotor.

I.   INTRODUCTION

Multirotors, renowned for their exceptional maneuver-

ability and flexibility, find applications in a wide variety

of scenarios, including field exploration, cave surveys, and

ambitious missions on outer planets [1], [2], [3]. How-

ever, a significant vulnerability of the multirotors is the

susceptibility to rotor failures. As reported in [4], NASA’s

Ingenuity helicopter, featuring a coaxial rotor configuration,

suffered rotor blade failures after three years of successful

operation, which eventually led to the end of its mission.

Rotor failures not only disrupt normal flight operations but

also pose serious safety risks to surrounding humans [5].

To ensure postfailure flight safety, an autonomous and

reliable rotor-failure-aware navigation system is essential

without peripherals. For the damaged quadrotor to achieve

IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026   6371

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 1 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-1.png>)

## 第 2 页

autonomous flight in unknown environments, flight stabil-

ity, collision avoidance, and dynamic feasibility must be

explicitly considered to cope with these practical challenges

as follows.

The first challenge lies in swiftly restoring flight stability

and achieving precise position tracking following rotor fail-

ures. When a quadrotor experiences a sudden rotor failure

during normal flight, it faces issues, such as attitude con-

trol divergence and altitude loss. Both active fault-tolerant

control (FTC) [6], [7] and passive FTC [8] are employed

to address rotor failures. Active FTC focuses on real-time

failure detection and diagnosis (FDD) and reconfiguring

the controller structure to manage faults dynamically. In

contrast, passive FTC leverages system redundancies and

predesigned robustness to handle faults without requiring

control reconfiguration [9]. Because of the quadrotors’ lim-

ited redundancies and the conservative nature of passive

FTC, active FTC is more extensively studied to improve

system performance following rotor failures.

FDD plays a critical role in providing failure informa-

tion for active FTC. Computation delay in FDD beyond the

acceptable threshold can result in the damaged quadrotors,

operating with the original controller structure, entering an

irreversible state. Therefore, the authors in [10] and [11]

assumed failure information is known a priori and do not

account for FDD computation delay. In reality, rotor failures

can occur in any of the quadrotors’ motors or propellers,

making it unobservable without effective FDD mechanisms.

Furthermore, rotor failures, such as propeller damage or

motor arm breakage, pose greater challenges for FDD com-

pared to predesigned, code-trigger motor-stopping failure.

Addressing the first challenge requires the development of

a carefully designed FDD algorithm alongside the control

reconfiguration strategy.

The second challenge lies in ensuring reliable percep-

tion and collision avoidance in unknown environments,

while accommodating altered dynamic feasibility following

rotor failures. To maintain thrust balance, the thrust of the

rotor opposite to the failed one is restricted to a lower ampli-

tude [12]. This constraint significantly alters the quadrotor’s

thrust-to-weight ratio and yaw torque, changing the safe

flight envelope and dynamic feasibility [13]. Consequently,

trajectory planning must account for the change in dynamic

feasibility before and after rotor failures. In addition, the

imbalance in yaw torque induces high-speed rotation and

vibration, severely degrading the perception performance

of autonomous navigation systems [14]. As a result, many

related studies rely on global positioning systems or motion

capture systems (MCSs) for postfailure trajectory track-

ing [12], [15], limiting their applicability in unknown and

complex environments. In scenarios lacking global infor-

mation and featuring unknown obstacles, global trajectory

tracking without real-time perception cannot ensure flight

safety. Addressing the second challenge requires a reliable

perception and trajectory planning system that accounts for

high-speed rotation and altered dynamic feasibility.

Based on the above observations and analysis, we pro-

pose a rotor-failure-aware navigation system for quadrotors

Fig. 1.   Autonomous waypoint navigation of a quadrotor with rotor

failure in the forest. a(1) is the Bird’s-eye view of the flight environment.

a(2) and a(3) Snapshots of third-person view from the real-world

experiment, where the quadrotor navigates through narrow passages.

b(1)–b(3) present the 3-D point cloud map and detailed views of the

experiment. The planned and flight trajectories are depicted as red and

blue paths, respectively. The start and destination points are marked with

orange squares, while four waypoints are highlighted with light blue stars.

in challenging environments. First, to enhance the FDD

speed for real-world rotor failures during different flight

phases, we propose a composite FDD mechanism that

integrates both model-based and model-free approaches,

by taking onboard revolutions per minute (RPM) and state

estimation as inputs. Second, to ensure collision avoidance

and maintain dynamic feasibility before and after rotor fail-

ures, we propose a rotor-failure-aware trajectory planning

method based on unconstrained nonlinear programming.

We design a light detection and ranging (LiDAR)-based

quadrotor platform equipped with four anti-torque plates

mounted on the landing gears to reduce the rotational speed

and enable reliable perception. Third, we conduct simula-

tions and experiments in various scenarios (see Fig. 1). The

primary contributions of this article are as follows.

1) An FTC system, integrating both composite FDD

and nonlinear model predictive controller (NMPC),

is proposed to ensure timely response and precise

trajectory tracking. The proposed method is proven

to prevent loss of flight control despite various kinds

of physical rotor failures.

2) A rotor-failure-aware planning method is devel-

oped to address the collision avoidance problem,

which can automatically generate feasible trajecto-

ries. Besides, the reliable quadrotor perception under

high-speed rotation is considered by a customized

LiDAR-based quadrotor, through mechanical design

and sensor selection.

6372   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 2 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-2.png>)

## 第 3 页

3) The proposed navigation system is extensively tested

in comprehensive simulations and real-world ex-

periments. To the best of the authors knowledge,

we are the first to successfully achieve post-failure

quadrotor   navigation   in   unknown   and   complex

environments.

The rest of this article is organized as follows. Related

work is reviewed in Section II. Sections III and IV present

the quadrotor dynamics and the overall system architecture.

The proposed navigation strategy is introduced in Section V.

Simulation and real-world experimental results are provided

in Section VI. Finally, Section VII concludes this article.

II.   RELATED WORK

In this section, we review prior work on the robust FTC

system and autonomous flight for quadrotors under rotor

failures. We highlight the challenges of fast FDD, dynamic

feasibility, and high-speed rotation, which impact the flight

safety of postfailure quadrotors in unknown environments.

A.   FTC and FDD Against Rotor Failures

Despite substantial advances in the safety flight control

of quadrotors, safety concerns about rotor failures hinder

their widespread application. In the scenario of losing a

complete rotor, only three rotors remain operational, caus-

ing the quadrotor to spin uncontrollably along the yaw axis

and experience high-speed rotation and severe vibration. To

address these issues, several control strategies are proposed,

including proportional–integral–derivative controller [10],

[11], linear quadratic regulator [16], and incremental non-

linear dynamic inversion [13]. The main idea of these meth-

ods is to maintain altitude and position control by sacrificing

yaw control. However, rotor failure information is generally

assumed to be known rather than acquired through real-time

FDD in the above works. The research on FDD primarily

focused on identifying motor and propeller damage, with

methods broadly categorized as model-based or model-free

approaches [17], [18], [19]. Unfortunately, the model-free

FDD method in [17] is limited to experimental validation

on minor propeller damage. Model-based methods aim to

quantify motor and propeller damage by leveraging the

quadrotor’s model and state estimation. For instance, Mao

et al. [19] proposed a method to assess partial propeller

damage by analyzing the relationship between motor speed

and thrust, coupled with a mismatch index. In contrast to

a partial rotor failure, FDD and FTC for a complete rotor

failure impose stricter requirements on detection efficiency.

To address this, Yu et al. [12] introduced a fixed-time ob-

server to estimate failures induced by code-injected motor

stoppage, while Ke et al. [8] presented a uniform passive

FTC for the quadrotor with up to three rotor failures without

relying on fault information. Despite these advances, exist-

ing works struggle with addressing the fast detection of both

propeller and motor failures across different flight stages.

Most current approaches either specialize in detecting a

single type of failure or are limited to specific operating

conditions, such as code-triggered motor failure during

hovering or slow-speed flight, where system dynamics are

relatively stable. Furthermore, the dynamic variability of

flight stages ranging from takeoff to trajectory tracking

adds complexity to the design of unified fault detection

systems.

B.   Postfailure Flight in Unknown Environments

Autonomous navigation flight under rotor failures is

a challenge for quadrotors in complex environments, due

to the degraded dynamic feasibility and high-speed body

rotation. Early studies in this field primarily focus on tra-

jectory planning under partial actuator failures (e.g., blade

tip loss and motor efficiency loss) [20], [21], [22], [23]

and external disturbances (e.g., suspended payload and

air drag) [24], [25], [26], [27]. Recent advancements in

trajectory planning incorporate maximum thrust limits to

analyze maneuverability change [21]. Nonetheless, they

rely on a simplified dynamic model and MCS, limiting the

practicality in unknown environments. Furthermore, rotor

failures enable the quadrotors to rotate at a high speed,

which causes motion blur in cameras and skewed point

cloud data in LiDAR-based perception systems. To address

this challenge, Sun et al. [14] compared the effectiveness

of event cameras and standard cameras for state estimation

in postfailure quadrotors. The experimental results demon-

strate that the event camera provides reliable localization

under low-light conditions and enables trajectory tracking in

outdoor environments. Besides, Chen et al. [28] developed a

self-rotating aerial robot with increased perception capabil-

ity and endurance, which achieves autonomous navigation

with high-speed body rotation. Yet, the trajectory planning

approach in [28] does not involve the system dynamics

change from rotor failures. In summary, autonomous nav-

igation in unknown environments for rotor-failure quadro-

tors remains a challenging problem, due to the degraded

dynamic feasibility and high-speed rotation. Furthermore,

the integration of FDD results into autonomous perception,

planning, and control has yet to be demonstrated on a

postfailure quadrotor.

III.   PRELIMINARIES

A.   Notation

Throughout this article, the set of real numbers is de-

noted as   R , while diag   [ d 1 ,   d 2 ,   d 3   ]   refers to a diagonal matrix

with   d 1   ,   d 2   , and   d 3   on its diagonal. For a matrix   A   ∈   R
m × n

or a vector   x   ∈   R
n
, the transpose is denoted by   A
T
or   x
T
,

respectively. The Euclidean norm of   x   is written as   ‖ x ‖ ,

defined by   ‖ x ‖   =
√
x T   x . The coordinate systems of the

quadrotor consist of two right-handed frames: the inertial

frame,   F w   :   { x w ,   y w ,   z w   } , with   z w   pointing upward, opposite

to gravity; and the body frame,   F B   :   { x B ,   y B ,   z B } , where

x B   points forward and   z B   aligns with the thrust direction

(see Fig. 2). The matrix and vector with the subscript   B

are represented in the body frame, while the matrix and

vector without a subscript are represented in the inertial

frame. The transformation from   F w   to   F B   is defined by the

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6373

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 3 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-3.png>)

## 第 4 页

Fig. 2.   Illustration of thrust index, inertial coordinates, body

coordinates, and flight trajectory for the quadrotor with rotor failures.

rotation matrix   R , which is parameterized by the quaternion

q   =   [ q w ,   q x   ,   q y ,   q z ]
T
.

B.   Quadrotor Dynamics

The quadrotor is modeled based on the rigid body

kinematic and dynamic equations as follows:

m 0   ¨ η   =   T   z B   −   RDR
T
v   +   m 0 g   (1)

˙ q   =
1

2
q   ⊗

[

0

w B

]

(2)

I v   α B   =   τ   −   w B   ×   I v   w B   −   A ( r )   (3)

where   η   represents the position of the quadrotor’s center

of gravity.   v ,   T   ,   D ,   m 0   , and   g   =   [0 ,   0 ,   − g 0   ]
T
denote the

velocity vector, total thrust, rotor-drag coefficient, the mass,

and the gravity vector. In the rotational dynamics,   ⊗   denotes

quaternion multiplication,   w B   =   [ p ,   q ,   r ]
T
represents the

angular velocity of frame   F B   relative to   F w , and   α B   is

the corresponding angular acceleration. The term   I v   de-

notes the quadrotor’s inertia matrix, while   τ   =   [ τ x   , τ y , τ z ]
T

is the total torque generated by the rotors. In addition,

A ( r )   =   [0 ,   0 ,   k   d ,ψ   r ]
T
represents the torque induced by

rotation motion, and   k   d ,ψ   is the aerodynamic yaw damping

coefficient. Details of the variables and parameters are listed

in the Nomenclature. It is noted that the above dynamic

model does not capture certain unmodeled effects such as

aerodynamic uncertainties, wind disturbance, and sensor

noise. While these factors may affect state estimation and

control accuracy, the proposed framework mitigates them

through the integration of LiDAR-inertial odometry and

NMPC.

The total thrust and rotor-induced torques depend on the

thrusts from the four rotors, expressed as

[

T

τ

]

=   M t   t   (4)

where   t   =   [ T 0 ,   T 1 ,   T 2 ,   T 3   ]
T
represents the thrust vector,

with each rotor thrust defined as   0   ≤   T i   =   k   n w
2

i   ≤   T   ,   T   is

the thrust limit of each motor, and   i   =   0 ,   1 ,   2 ,   3 . Here,   k n   is

the thrust coefficient of the propeller, and   w i   is the rotation

speed of the   i th motor. The control effectiveness matrix   M t

is given by

M t   =

⎡

⎢

⎢

⎢

⎣

1   1   1   1

−
√
2

2
r d

√
2

2
r d

√
2

2
r d   −
√
2

2
r d

−
√
2

2
r d

√
2

2
r d   −
√
2

2
r d

√
2

2
r d

− κ t   − κ t   κ t   κ t

⎤

⎥

⎥

⎥

⎦
(5)

where   r d   is the half roll or pitch rotor-to-rotor distance, and

κ t   denotes the yaw torque coefficient. For real-time control

applications, the motors exhibit a delay in reaching com-

manded thrust levels. To account for this, we incorporate

motor dynamics into the model as

˙ T i   =
1

σ
( u i   −   T i   )   (6)

where   σ   is a time constant derived from empirical data and

u i   represents the command input.

IV.   SYSTEM OVERVIEW

A.   Software Framework

To enable autonomous quadrotors flight under rotor fail-

ures, the software framework illustrated in Fig. 3, compris-

ing perception, planning, and control modules, is integrated

into the onboard computer. The onboard computation is

carried out on an NVIDIA Jetson Orin NX, a powerful

embedded and edge computing platform equipped with an

8-core CPU, a 1024-core GPU, and 16 GB of RAM. This

hardware runs Ubuntu and robot operating system (ROS),

and provides sufficient computational power for real-time

NMPC and perception modules. Communication between

the onboard computer and the flight controller is facilitated

via MAVROS [29]. The quadrotor’s software system pri-

marily consists of the following subsystems.

1)   Control Unit:   The high-level system comprises the

FTC framework, including a controller and an FDD module,

both operating at 200 Hz on the NVIDIA Jetson Orin NX

and ultimately outputting the desired RPMs for the four mo-

tors. The low-level control unit maintains closed-loop con-

trol of RPM, which consists of the flight controller (Kakute

H7 V1.3) and an electronic speed controller (ESC, Tekko 32

F4). The control process involves the following steps. The

flight controller receives the desired RPM commands from

the NVIDIA Jetson Orin NX and transmits digital signals

to the ESC via the DShot protocol. The ESC decodes the

DShot signals and adjusts motor speed by controlling the

voltage and current. It also measures the actual motor speed

using built-in sensors and sends this feedback to the flight

controller via the DShot protocol. Based on the feedback

RPM data, the flight controller refines the control signals to

achieve precise closed-loop motor speed regulation.

2)   Planning Unit:   To generate rotor-failure-aware tra-

jectories in complex environments, we propose a planning

module integrated into the onboard computer that processes

point clouds captured by onboard sensors. The real-time

planner is designed to produce smooth, obstacle-free tra-

jectories based on real-time perception, which is presented

in the following section.

6374   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 4 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-4.png>)

## 第 5 页

Fig. 3.   Proposed system consists of three main components: perception, planning, and control.

Fig. 4.   Platform and components description of the designed quadrotor.

B.   Quadrotor Platform Design

All experiments are performed on a custom-designed

and assembled quadrotor platform with a wheelbase of 250

mm. The hardware specifications of this platform are pre-

sented in Fig. 4. The platform weighs 1150 g and measures

31.6   ×   31.6   ×   18.2 cm
3
. It is powered by a 2300   mAh

lithium-polymer battery and equipped with four 2550 KV

brushless motors and 5-in three-blade propellers. When a

rotor failure occurs, the imbalance in yaw torque causes

the quadrotor to enter a high-speed spinning motion ac-

companied by intense vibrations. Under these conditions,

the efficiency of state estimation and mapping significantly

deteriorates. First, the inertial measurement unit (IMU) is

subjected to substantial centrifugal acceleration, resulting

in increased noise and errors in the measurement of ac-

celeration and angular velocity [14]. Second, the odometry

accuracy degrades due to motion blur and scan distortions

caused by high-speed motion [28]. The FAST-LIO2 algo-

rithm [30], an efficient and robust LiDAR-inertial odometry

framework, is utilized. Besides, the mechanical design and

sensor selection contribute to meeting the demands of lo-

calization and mapping during the high-speed self-rotation

of the postfailure quadrotors.

The spin motion of the quadrotor following rotor failures

originates from the counter-torque produced by the rotating

propellers, with the yaw torque magnitude expressed as

τ z   =   [ − k t   ,   − k t   ,   k t   ,   k t   ] [ T 0 ,   T 1 ,   T 2 ,   T 3   ]
T
(7)

where   τ z   denotes the yaw torque acting on the quadrotor. In

the event of rotor failures, the imbalance in   τ z   leads to an

increase in the spin speed   r   until the air resistance generated

by rotation,   − k   d ,ψ   r , balances   τ z . To mitigate excessive spin

speed, a viable strategy is to adjust the torque coefficient

k t   and the air resistance coefficient   k   d ,ψ   . Therefore, we

improve the quadrotor platform with four anti-torque plates

mounted on the landing gears. These plates increase air

resistance and compensate for the motor’s counter-torque.

The anti-torque plates have a width of 35 mm and a length of

77 mm. The plates have a large projected area in the vertical

plane coinciding with the arm, which generates large air

resistance during quadrotor spinning, thereby increasing

the air resistance coefficient   k   d ,ψ   . Moreover, the airfoil

design allows for creating torque in the opposite direction of

the propeller’s counter-torque, thereby reducing the torque

coefficient   k t   . The torque coefficient   k t   is obtained from

a power test using a professional test bench, provided by

Shenzhen Deep Exploration Technology Company, Ltd.
1

The yaw damping coefficient is identified from rotor-failure

flight experiments. These procedures ensure that both pa-

rameters reflect the actual quadrotor dynamics. The Livox

MID-360 LiDAR and an IMU are selected as the primary

sensors (see Fig. 4). The perception under high-speed rota-

tion is alleviated through the 360
◦
horizontal field-of-view

(FoV) of the Livox MID-360 LiDAR for omni-directional

environmental perception. Simultaneously, the IMU oper-

ates at a frequency of 333 Hz, providing estimates of the

quadrotor’s acceleration and angular velocity. Data from

both the LiDAR and IMU are processed by an onboard

extended Kalman filter.

V.   ROTOR-FAILURE-AWARE FLIGHT SYSTEM DESIGN

In this section, we propose a rotor-failure-aware flight

system, enabling safe and stable flight of the postfailure

quadrotors. We introduce an NMPC-based controller to

compute the control commands by solving an optimal

control problem in a receding horizon manner (see Sec-

tion V-A). We cannot ignore the influence of FDD delay on

control reconfiguration. Therefore, we propose a composite

FDD with onboard data of RPM and LiDAR odometry (see

1   [Online]. Available: http://www.szde-tech.com/

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6375

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 5 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-5.png>)

## 第 6 页

Section V-B). Finally, we present a polynomial trajectory

representation method and formulate a nonlinear trajectory

optimization problem that incorporates multiple constraints

(see Section V-C).

A.   NMPC Design

By defining the quadrotor state as   x   =   [ η
T
,   q
T
,   ˙ η
T
,

w
T
,   t
T
]
T
and the control input as   u   =   [ u 0 ,   u 1 ,   u 2 ,   u 3   ]
T
,

the quadrotor dynamics can be expressed in discrete-time

form as   x k + 1   =   f   ( x k   ,   u k   )   . The NMPC framework seeks to

minimize a cost function defined by the errors between the

reference and predicted states over a finite-time horizon

t N   ∈   [ t ,   t   +   h ]   . The step size is determined by   dt   =   h / N ,

where   N   represents the number of time steps and   h   is the

horizon length. The constrained optimization problem can

be formulated as

u k : k + N − 1   =   min

u
y
T

N   Q N   y N   +

k + N − 1
∑

i = k

y
T

i   Qy i   +   u
T

i   R N   u i

s.t.   x i + 1   =   f   ( x i ,   u i   ) ,   i   =   k ,   k   +   1 , . . . ,   k   +   N   −   1

u   ≤   u   ≤   u ,   w   ≤   w   ≤   w .   (8)

Here,   k   denotes the current time step, and   x k : k + N   refers to

the predicted state trajectory. The weighting matrices   Q ,

Q N   , and   R N   are used to tune the optimization process.   u ,

u ,   w , and   w   represent the lower and upper bounds of the

control input and angular velocity, respectively.

Under normal flight conditions, the control input limit is

set as   u   =   T max 1 4 × 1   . If a rotor failure is identified by the fault

detection module, the   i th element of   u   is updated to reflect

the fault condition by setting   u   i   =   u i   =   0   for the failed rotor.

For a quadrotor experiencing rotor failures, achieving

full attitude control becomes unfeasible, necessitating the

sacrifice of controllability in the yaw channel. To address

this, a tilt-prioritized control strategy proposed in [31] is

employed to manage the reduced-attitude error (i.e., pitch

and roll channels)   ˜ q xy   and the yaw error   ˜ q z   independently.

The attitude error is defined as

˜ q   =   q r   ⊗   q
− 1
=   [ q e , w ,   q e , x   ,   q e , y ,   q e , z ]
T
(9)

where   q r   represents the reference attitude, and   q   denotes the

current attitude. Next, the attitude error is decomposed into

its   z   and   xy   components,   ˜ q   =   ˜ q z   ◦   ˜ q xy .

Using   the   reduced-attitude   error   vector   ˜ q e   =

[˜ q xy , x   ,   ˜ q xy , y ,   q
2

e , x   +   q
2

e , y ,   ˜ q z , z ]
T
, the cost vector   y i , the

block-diagonal weight matrices   Q , and   Q N   for the running

costs are constructed as follows:

y i   =
[
η   −   η re f   ,   ˜ q e ,   v   −   v re f   ,   w   −   w re f   ,   t   −   t re f

] T
(10)

Q   =   diag   ([ Q p ,   Q q ,   Q v   ,   Q w ,   Q t   ])   (11)

Q N   =   Q .   (12)

B.   Composite FDD for Different Flight Stages

Rotor failures in quadrotors primarily occur in two

critical components: motors and propellers. Motor failure

typically results from overheating caused by excessive load

or inadequate cooling, while propeller failure is often due

to physical damage from impacts or material fatigue. To

address rotor failures, active FTC methods rely on the rapid

detection of such failures as a prerequisite. This article intro-

duces a composite FDD system that integrates model-based

and model-free approaches to enhance both diagnosis speed

and accuracy.

For motor failure diagnosis, we employ the real-time

motor speed   ˆ ω i   reported by the ESC via DShot telemetry.

The estimated speed is compared against the reference

motor speed   ω i , and the motor failure index is defined as

M i   =   ˆ w i / w i .   (13)

When the condition   M i   ≤   γ M   is satisfied, where   0   < γ M   ≤   1

denotes the motor failure threshold, the control mode is

switched to FTC mode.

For diagnosing propeller failure during trajectory track-

ing, observers for translational and rotational dynamics are

designed as follows:

ˆ T   a   =   T   f   z B   +   m 0 g   −   m 0   ¨ η   f   −   RDR
T
v   (14)

ˆ τ a   =   τ   f   −   I v   α B ,   f   −   w B ,   f   ×   I v   w B ,   f   −   A ( r )   (15)

where   ˆ T   a   and   ˆ τ a   represent the estimated loss of thrust and

torque, respectively. Here,   T   f   and   τ   f   denote the estimated

thrust and torques, with the thrust of each rotor obtained

via rotor speed measurement. Variables   ¨ η   f   ,   α B ,   f   , and   w B ,   f

are the measured acceleration, angular acceleration, and

angular velocity from the low-pass filter. The combined

thrust and rotor-induced torques depend on the thrusts of

the four rotors as
[

||   ˆ T   a ||

ˆ τ a

]

=   M t   t ∗   (16)

where   t ∗   =   [ ˆ T 0 ,   ˆ T 1 ,   ˆ T 2 ,   ˆ T 3   ]
T
represents the thrust loss for

the four rotors, and   M t   is the control effectiveness matrix.

Propeller damage is quantified using the following index:

P i   =   ˆ T i / T   .   (17)

When   P i   > γ P   where   0   < γ P   ≤   1   serves as the trigger

threshold, the   i th propeller is classified as failed and iso-

lated. The failure information of the   i th propeller is sub-

sequently transmitted to trigger controller reconfiguration

and trajectory planning.

During takeoff, the quadrotor typically operates at a

low altitude, leaving minimal room for recovery or cor-

rective maneuvers in the event of a rotor failure. Com-

pared to the trajectory tracking phase, the available reac-

tion time during takeoff is significantly reduced, increas-

ing the likelihood of a crash. To address this, a low-pass

filter-based failure detection method is designed, utilizing

acceleration   ¨ η   f   =   [ ¨ η   f   , x   ,   ¨ η   f   , y ]
T
and angular acceleration

α B f   =   [ α B f   , x , α B f   , y ]
T
for timely failure detection.

For an ideal autonomous vertical takeoff without rotor

failures, the quadrotor rapidly increases motor speed to

generate sufficient vertical acceleration to reach the desired

altitude while ensuring equal thrust among four motors to

avoid lateral movement. However, in the event of both motor

6376   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 6 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-6.png>)

## 第 7 页

and propeller failures during takeoff, the quadrotor experi-

ences a pronounced state response abnormality, including

significant angular and linear accelerations. According to

the above observations, the failure of the Rotor #0 can be

detected using the following index:

Q 0   =

⎧

⎪
⎨

⎪
⎩

1 ,   if   ¨ η   f   , x   ≥   γ Q , 0

¨ η   f   , y   ≤ − γ Q , 1

0 ,   otherwise

(18)

where   γ Q , 0   and   γ Q , 1   are the trigger thresholds. The angular

accelerations   α B f   , x   and   α B f   , y   can be also used to compared

with trigger thresholds   γ Q , 2   and   γ Q , 3   to determine the rotor

failure. When   Q 0   =   1 , the failure of Rotor #0 is determined.

Similarly, failures in Rotor #1, #2, and #3 can be detected

with filtered acceleration and angular acceleration.

Beyond complete rotor failures, the FDD framework

can also detect the partial thrust reductions (e.g., due to

wear, overheating, or intermittent performance) by combin-

ing a motor-side cue and a propeller-side cue. Intermittent

degradations are detectable if they persist within a short

observation window or appear with sufficient frequency.

Certain mechanical anomalies, such as shaft misalignment,

typically manifest as speed–thrust inconsistencies and are

therefore also within the detectable scope of the proposed

FDD. Extremely subtle or very short-lived anomalies may

remain undetected, suggesting future extensions that incor-

porate vibration or thermal cues.

C.   Rotor-Failure-Aware Trajectory Planning

In motion planning, the initial collision-free path is

generated using the dynamic A ∗   algorithm [32] as the

front–end, while the proposed planning method refines the

trajectory in the back–end. For the optimization process,

the rotor-failure-aware planning framework is designed to

adjust spatio-temporal trajectories efficiently. This frame-

work enables linear-complexity deformation of flat-output

trajectories, which can then be used to reconstruct the full

state as defined in (1)–(3).

For a polynomial trajectory with   M   segments in   m

dimensions and a degree   N 0   =   2 s   −   1   (where   s   =   3   is the

integrator chain order), a linear-complexity mapping is

defined as

c   =   M ( q
p
,   T
p
)   (19)

where   c   =   ( c
T

1   , . . . ,   c
T

M   )
T
represents the polynomial coeffi-

cient matrix [1]. The mapping   M ( q
p
,   T
p
)   smoothly relates

the intermediate waypoints   q
p
=   ( q 1 , . . . ,   q M − 1   )
T
and time

allocation   T
p
=   ( T 1 , . . . ,   T M   )
T
to   c . Using   M ( q
p
,   T
p
)   , the

optimization variables are transformed into   { q
p
,   T
p
} . The

overall trajectory   p ( t   )   and its individual segment   p g ( t   )   are

expressed as

p ( t   )   =   p g ( t   −   t g − 1   )   ∀ t   ∈   [ t g − 1 ,   t g ]   (20)

p g ( t   )   =   c
T

g   β ( t   )   ∀ t   ∈   [0 ,   T g ]   (21)

where   β ( t   )   =   [1 ,   t , . . . ,   t
N 0   ]
T
denotes the natural polyno-

mial basis. The trajectory generation for the quadrotor

is formulated as an unconstrained nonlinear optimization

problem

min

q p , T   p
[ J t   ,   J s ,   J d   ,   J c ]   ·   λ
p
(22)

where   J t   ,   J s ,   J d   , and   J c   penalize total time, trajectory

smoothness, dynamic feasibility, and collision avoidance,

respectively. The weighting vector   λ
p
=   [ λ t   , λ s , λ d   , λ c ]
T

balances the tradeoffs among these objectives.

To enhance navigation efficiency, the total time is

minimized as

J t   =

M
∑

g = 0

T g   (23)

where   T g   represents the duration of the   g th trajectory

segment.

The smoothness penalty   J s   is defined as the integral of

the squared   s th order derivatives of the trajectory

J s   =

∫   t   M

t 0

‖ p
( s )
( t   ) ‖
2

2   d t .   (24)

Since the trajectory is represented as a piecewise polyno-

mial, this integral can be efficiently computed analytically.

In reference to [1], we impose limits on linear velocity,

acceleration, and jerk to ensure dynamic feasibility during

trajectory generation. The corresponding cost function is

defined as

J d   =   J d , v   +   J d , a   +   J d ,   j   (25)

J d , v   =

k
∑

i = 1

max
{
˙ p
2
( t i   )   −   v
2

max ,   0
}
(26)

J d , a   =

k
∑

i = 1

max
{
¨ p
2
( t i   )   −   a
2

max ,   0
}
(27)

a max   =

{

a max ,   f   ,   if failure is detected by FDD

a max , n ,   otherwise
(28)

J d ,   j   =

k
∑

i = 1

max

{
...

p
2
( t i   )   −   j
2

max ,   0

}

(29)

where   v max   and   j max   are the predefined velocity and jerk

thresholds in normal flight conditions.   a max , n   and   a max ,   f

represent the acceleration thresholds before and after rotor

failures, respectively.

To maintain thrust balance along the vertical axis   z w

under conditions of zero vertical acceleration ( a z   =   0   ) and

velocity ( v z   =   0   ), the equations of motion are given as

m 0 a xy   =   T z B , xy   −   f   xy

m 0 a z   =   T z B , z   −   m 0 g 0   (30)

where   z B , xy   and   z B , z   are the horizontal and vertical compo-

nents of the unit thrust direction vector   z B .   a xy   represents

horizontal acceleration, and   f   xy   denotes the rotor drag in

the horizontal plane. Given   ( z B , xy   )
2
+   ( z B , z   )
2
=   1 , the thrust

constraint can be expressed as

T
2
−   ( m 0 g 0   )
2
=   (   f   xy   +   m 0 a xy   )
2
(31)

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6377

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 7 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-7.png>)

## 第 8 页

a xy   =

√
T   2   −   ( m 0 g 0   )   2   −   f   xy

m 0

.   (32)

To ensure flight safety, we conservatively assume that

the rotor opposite to the faulty one is nonfunctional, re-

sulting in the thrust loss from two rotors for a postfailure

quadrotor. For a postfailure quadrotor, the available thrust

is constrained by   0   ≤   T   ≤   T   f   , max   =   2 T   , and the aerody-

namic drag in the horizontal plane satisfies   f   xy   ≤   f max   =

‖ RDR
T
‖ v max   . Under these constraints, the acceleration

limit is updated as

a max ,   f   =   γ a ,   f

∣

∣

∣

∣

∣

∣

√

T
2

f   , max
−   ( m 0 g 0   )   2   −   f max

m 0

∣

∣

∣

∣

∣

∣
(33)

where   0   < γ a ,   f   ≤   1   is a safety factor to enhance flight

reliability. To ensure safe operation under rotor failure

conditions, dynamic feasibility constraints are explicitly

considered. The bounds on velocity and jerk are defined

in (26) and (29), respectively. Their threshold values are

selected empirically based on the characteristics of the

quadrotor platform and extensive experimental observa-

tions, following a similar practice to that in [33] and [34]. By

contrast, the acceleration constraint updated in (33) serves

as the primary safety limitation in postfailure scenarios, as it

directly reflects the reduced actuation capability after rotor

degradation. Although we do not explicitly model efficiency

losses or battery degradation, our trajectory optimization

already includes total time minimization, which serves as

a proxy for energy consumption. This reflects the fact that

shorter flight times typically correspond to reduced power

usage.

Obstacles are represented as planes defined by the

equation

( x
p
−   s
p
)
T
v
p
=   0 ,   x
p
∈   R
3
(34)

where   s
p
∈   R
3
denotes a point on the plane, and   v
p
∈   R
3

is the normal vector pointing toward the free space. To

quantify the relationship between a given point   p
p
∈   R
3
and

the obstacle, the distance   d o   to the plane is computed as

d o   =   ( p
p
−   s
p
)
T
v
p
.   (35)

The cost   J c   is expressed as

J c   =

κ
∑

i = 0

max
{(
C o   −   d o ( p ( t i   ))
)
,   0
} 3
(36)

where   C o   denotes obstacle clearance and   d o   depends on the

position.

VI.   SIMULATION AND REAL-WORLD EXPERIMENTS

We evaluate the effectiveness of the proposed method

through   a   combination   of   simulations   and   real-world

experiments. This section focuses on addressing three

critical questions: 1) Can the control system handle motor

and propeller failures, achieving flight stability without

prior knowledge of the failure? (refer to Sections VI-A

and   VI-B.)   2)   Can   the   navigation   module   generate

TABLE I

Parameters of the Quadrotor Dynamics

dynamically   feasible   and   collision-free   trajectories   in

cluttered environments, even with unknown obstacles and

low-light conditions? (refer to Section VI-C.) 3) How

does the rotor-failure-aware framework perform in the

wild? (refer to Section VI-D.) The physical parameters

of the quadrotor are listed in Table I. For trajectory

planning,   the   unconstrained   optimization   problem   is

solved   using   LBFGS   [35].   The   NMPC   problem   is

handled   by   the   ACADO   [36]   toolkit   in   conjunction

with qpOASES [37], operating at a frequency of 200 Hz.

The horizon length   N   and the time step   dt   are set to 20 and

50 ms, respectively. The parameters of the FTC system are

specified as   Q p   =   diag   (100 ,   100 ,   600)   ,   Q v   =   diag   (5 ,   5 ,   5)   ,

Q q   =   diag   (60 ,   60 ,   60 ,   60)   ,   Q w   =   diag   (1 ,   1 ,   1)   ,   Q t   =

diag   (1 ,   1 ,   1 ,   1)   ,   R N   =   diag   (1 ,   1 ,   1 ,   1)   ,   γ M   =   0 . 2   ,   γ P   =   0.8.

The weighting vector   λ
p
=   [10 . 0 ,   1 . 0 ,   10000 . 0 ,   10000 . 0]
T

balances the tradeoffs among optimization objectives and

the safe distance is 0.3 m. To quantitatively evaluate the

tracking performance, let   η t   =   [ x t   ,   y t   ,   z t   ]
T
denote the UAV

position at time   t , and   η r   =   [ x   r   ,   y   r   ,   z r   ]
T
the corresponding

reference position. The root-mean-square error (RMSE) of

trajectory tracking is given by

e t   =

√
∫   t 2

t 1
‖ η t   −   η r   ‖ 2   dt

t 2   −   t 1

(37)

where   [ t 1 ,   t 2   ]   represents the evaluation time interval.

A.   Simulation of FTC System

To validate the proposed methods, we compare the

efficiency and accuracy of the FDD and FTC approaches

with two state-of-the-art algorithms: the uniform passive

FTC method [8], which operates without FDD, and the

fixed-time FDD-based active FTC method [12]. Since [12]

is not open-source, we combine the fixed-time FDD with

NMPC to form one comparison. The benchmark methods

are renamed as UnifP [8] and FixedA [12]. Four groups of

tests are arranged to verify the robustness of the proposed

method under motor or propeller failures, as sketched in

Fig. 5. In Test #1 and Test #2, the propeller failure and

motor failure are injected during flying, which are involved

during the takeoff in Test #3 and Test #4, respectively.

1)   FTC During Flight:   In Tests #1 and #2, we evaluate

the FTC performance with the lemniscate trajectory at a

speed of 2.0 m/s with FixedA [12] and our method. The

complete failure of Propeller #0 takes place during hovering

or trajectory tracking, where each group contains 20 flight

6378   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 8 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-8.png>)

## 第 9 页

Fig. 5.   Four groups of tests are arranged to verify the robustness of the proposed method under both motor and propeller failure. In Test #1 and Test

#2, the rotor failure is injected during trajectory tracking. In Test #3 and Test #4, the rotor failure is involved during quadrotor takeoff.

TABLE II

Performance Comparison of the FTC System During Trajectory Tracking

Fig. 6.   Simulation visualization [2] with the proposed method in Test

#1, where the propeller-ejection failure occurs during quadrotor

hovering. The green and red paths indicate the reference lemniscate

trajectory and the real flight trajectory, respectively.

tests. The specific results are shown in Table II. Fig. 6

shows visualization with the proposed method in Test #1,

where the propeller-ejection failure occurs during quadrotor

hovering. Fig. 7(a) shows the flight trajectory visualizations

with the proposed method in Test #1 during quadrotor trajec-

tory tracking. In Fig. 7(b), the thrust-loss-based estimation

Fig. 7.   FDD and FTC results using the proposed method in Test #1

where the failure of Propeller #0 occurs during quadrotor trajectory

tracking. (a) The visualization of the reference and flight trajectories. (b)

Estimation result of the thrust coefficient loss for four propellers. (c) Time

history of thrust and state responses controlled by the proposed FTC.

method identifies an abnormal thrust command from rotor 0,

which exceeds the critical threshold of 80%, enabling fault

diagnosis to be completed within 0.184 s. In contrast, the

FDD time using FixedA [12] is 0.253 s. Fig. 7(c) illustrates

the state response during trajectory tracking. After a failure,

the quadrotor requires nearly 3 s to restore stability in roll

and pitch attitudes, while entering a high-speed yaw spin

mode with an angular velocity of 11.0 rad/s. In Test #2,

the motor-speed-based FDD method detects an abnormal

motor speed, completing fault diagnosis within 0.028   s ,

while the FDD time using [12] is 0.225 s. The success rates

(SucR) for our method in flying phase of Tests #1 and #2

are 90% and 100%, higher than those of 60% and 70%

achieved by FixedA [12]. In addition, the false alarm rate

(FAR) and missed detection rate (MDR) of both methods

are 0%. These findings highlight that designing specific

FDD methods tailored to distinct types of rotor failures

significantly enhances FDD efficiency, thereby improving

SucR and flight safety.

2)   FTC During Takeoff:   We conduct Tests #3 and

#4 to evaluate rotor failures of Motor #0 during takeoff,

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6379

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 9 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-9.png>)

## 第 10 页

TABLE III

Performance Comparison of the FTC System During Hovering.

(Success:    ; Fail: × )

and the results are presented in Table III. The quadrotor’s

acceleration and angular acceleration measurements reach

the predefined thresholds, enabling fault detection to be

completed within 0.020 s. The FDD times for FixedA [12]

under propeller and motor failures are 0.195 and 0.190 s,

respectively. The minimum altitudes (MiniA) for [8], [12],

and the proposed method are   − 0.262,   − 9.278, and 0 m, re-

spectively. The results demonstrate that the takeoff attempts

in [8] and [12] result in crashes, whereas the proposed

method ensures a successful and stable takeoff despite rotor

failures. Similar results are repeated in Test #4. Compared to

trajectory tracking flights in Tests #1 and #2, the allowable

time for FDD during takeoff is more stringent, necessi-

tating high-efficiency FDD and FTC methods specifically

designed for this flight stage.

We evaluate the computational performance of the

NMPC on NVIDIA Jetson Orin NX at a frequency of

200 Hz. The mean computational time is 1.88 ms, while

the maximum time is 3.17 ms. The result confirms that

this platform provides sufficient computational capability

for the real-time operation of NMPC in quadrotor control.

However, achieving such high rates on lower-power plat-

forms, such as Raspberry Pi, is challenging due to their

limited computation capability. In such cases, it is necessary

to either lower the NMPC frequency or to develop a more

efficient solver for the NMPC optimization problem in order

to ensure feasible real-time operation.

B.   Experiments on FTC System

We conduct trajectory tracking tests in closed-loop flight

experiments to validate the proposed algorithm, encompass-

ing both fault detection and control reconfiguration. Rotor

failures are induced in the quadrotor by code-triggered

motor-stopping failure, hitting and unloading the propeller.

As illustrated in Fig. 8(a), an experiment operator strikes

the propellers of the hovering quadrotor directly with a

wooden stick, simulating a collision that physically jams

the motor temporarily. The quadrotor’s propeller is slicing

through a sponge, and the quadrotor momentarily tilts due

to the external collision force and motor failure. This motor

stops during the collision, triggering the FDD mechanism

for motor failure. Fig. 8(b) shows the expected and actual

RPMs of the four motors. At   t   =   5 . 102   s, the actual and

expected RPMs are 10 185 and 1528 r/min, respectively. In

addition, since normal motor speed tracking is observed at

t   =   5 . 075   s, it can be inferred that the FDD completes within

27 ms. As depicted in Fig. 8(c), once FDD is completed and

Fig. 8.   Experimental results of the proposed method under motor

failure. (a) Snapshots of inducing motor-stopping failure by striking the

propeller with a wooden stick. (b) Comparison of the reference RPM and

real-time measured RPM for all four motors. (c) Time history of the

thrust and state responses controlled by the proposed FTC system.

Fig. 9.   Experimental results of trajectory tracking against

motor-stopping failure.

the control system transitions to FTC mode, the speeds of

the two motors adjacent to the faulty motor rapidly increase

to counteract gravity, while the opposite motor to the faulty

motor generates minimal thrust to maintain stability. The

quadrotor’s altitude initially drops from hovering height,

1.0–0.45 m but subsequently recovers to 1.0 m while under-

going 11.0 rad/s rotation. Furthermore, two experiments of

motor-stopping failure are conducted by code-trigger way

when the quadrotor is tracking a lemniscate trajectory at a

speed of 1.0 m/s as shown in Fig. 9. The maximum tracking

errors of the two experiments are 0.32 and 0.34 m, while

the RMSEs are 0.15 and 0.15 m, respectively.

We also evaluate trajectory tracking performance by

actively unloading a propeller, as illustrated in Fig. 10(a).

The lemniscate trajectory spans dimensions of 6.0 m in

the   x -direction, 3.0 m in the   y -direction, and 1.0 m in

the   z -direction with maximum velocity 1.0 m/s. Fig. 10(b)

presents the RMSE for position estimation and tracking,

where the MCS provides ground truth positions [38]. The

position estimation RMSEs during hovering and trajectory

tracking are both 0.07 m. The tracking RMSE during hov-

ering is 0.06 m, which increases to 0.14 m during trajec-

tory tracking. Despite high-speed rotation, the quadrotor

demonstrates reliable tracking performance and stability

in the roll and pitch channels, as shown in Fig. 10(c). In

addition, although the proposed system shows strong per-

formance in both simulations and real-world experiments,

6380   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 10 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-10.png>)

## 第 11 页

Fig. 10.   FDD and FTC results of the proposed method against

propeller-unloading failure. (a) Autonomous flight following a

lemniscate trajectory despite the removal of a propeller. (b) Position

estimation and trajectory tracking errors. (c) Time history of thrust and

state responses controlled by the proposed FTC system.

Fig. 11.   Autonomous waypoint navigation in an indoor environment

with surrounding obstacles against propeller-unloading failure. (a) and

(b) Front-view and side-view snapshots from the real-world experiment.

(c) and (d) First and second rounds of flight trajectory visualizations

within the 3-D point cloud map of the waypoint navigation experiments.

challenges from unmodeled dynamics, including aerody-

namic uncertainties, environmental disturbances, and sen-

sor degradation, can further impact postfailure quadrotor

flight. Incorporating robust or adaptive components into the

control and planning framework will be a valuable future

research direction.

C.   Autonomous Indoor Navigation

To fully evaluate the autonomous navigation capability

of the proposed planning method, we conduct waypoint nav-

igation experiments in indoor environments. The quadrotor,

with one propeller unloaded, undergoes two types of tests:

1) the quadrotor navigates through six predefined waypoints

while encountering manual-moving obstacles to assess its

obstacle avoidance performance in complex environments

(see Fig. 11) and 2) the quadrotor’s autonomous navigation

capability is further tested under low-light conditions and

cluttered obstacles to evaluate its performance in a dark

environment.
2
The total flight time is 66.7 s in Fig. 11,

during which the quadrotor operates autonomously with

maximum velocity 1.0 m/s. With no prior knowledge of the

environment apart from the six predefined waypoints, the

planner efficiently calculates smooth trajectories, enabling

the quadrotor autonomous navigation despite an operator

moving the obstacles (see the marked obstacles in Fig. 11).

The RMSE in flight is 0.08 m and the maximum rotation

speed is 10.7 rad/s. The computation times of the navigation

modules running on the NVIDIA Jetson Orin NX are also

analyzed. The average processing time for the LiDAR iner-

tial odometry and the trajectory planner is less than 20 ms.

D.   Autonomous Flight in the Wild

We conduct outdoor flight experiments in an unknown

forest, covering an area of around 30   ×   20 m
2
as illustrated

in Fig. 1. Compared to the indoor experiments, the outdoor

tests present additional challenges. The forest features trees

of varying thicknesses and diverse natural vegetation. The

passage, with a minimum width of less than 1.0 m, requires

the quadrotor to adjust its altitude and position to navigate

the cluttered environment. Wind disturbances with varying

speeds and directions cause branches and leaves to sway, ad-

versely affecting map, plan, and control stability. As shown

in Fig. 1, the quadrotor successfully navigates through a

dense area of trees with velocity 0.8   m / s   , where the RMSE

in flight is 0.09 m and the maximum rotation speed is 12.6

rad/s. The results highlight the robustness of the proposed

navigation system in handling outdoor environments.

VII.   CONCLUSION

In this study, we underscore the importance of ensuring

autonomous navigation and flight stability for a quadrotor

experiencing rotor failures in unknown environments. To

meet these critical requirements, we design a composite

FDD-based FTC system that actively and promptly ac-

quires information on both motor and propeller failures,

while mitigating vibrations caused by rotor imbalance from

takeoff to trajectory tracking. Furthermore, we propose

a rotor-failure-aware planning algorithm that formulates

an optimization problem incorporating quadrotor dynamic

feasibility and obstacle avoidance. Our approach systemat-

ically addresses the challenges of achieving collision-free

flight in challenging environments for quadrotors with ro-

tor failures. Comprehensive simulations and experimental

validations demonstrate the practicality and effectiveness

of the proposed method. Nevertheless, the current system

has limitations. In particular, scenarios involving dual rotor

loss present severe challenges to controllability that are

not yet addressed in this work. Furthermore, strong wind

conditions can introduce unpredictable disturbances that

degrade control performance. Addressing these scenarios

will be an important direction for future research.

2   [Online]. Available: https://sojustfish.github.io/Rotor-Failure-Aware/

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6381

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 11 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-11.png>)

## 第 12 页

REFERENCES

[1]   X. Zhou et al., “Swarm of micro flying robots in the wild,”   Sci. Robot. ,

vol. 7, no. 66, 2022, Art. no. eabm5954.

[2]   C. Cui, X. B. Zhou, M. Wang, F. Gao, and C. Xu, “FastSim: A

modular and plug-and-play simulator for aerial robots,”   IEEE Robot.

Automat. Lett. , vol. 9, no. 6, pp. 5823–5830, Jun. 2024.

[3]   W. Tabib, K. Goel, J. Yao, C. Boirum, and N. Michael, “Autonomous

cave surveying with an aerial robot,”   IEEE Trans. Robot. , vol. 38,

no. 2, pp. 1016–1032, Apr. 2022.

[4]   A. Witze, “First aircraft to fly on Mars dies—but leaves a legacy of

science,”   Nature , vol. 626, no. 7998, pp. 244–244, 2024.

[5]   E. Ackerman, “Swiss post suspends drone delivery service after

second crash,”   IEEE Spectr. Technol. Eng. Sci. News , vol. 42, no.

1, pp. 10–20, Jul. 2019.

[6]   Y. H. Wu, K. J. Hu, X. M. Sun, and Y. H. Ma, “Nonlinear control of

quadrotor for fault tolerance: A total failure of one actuator,”   IEEE

Trans. Syst., Man, Cybern. Syst. , vol. 51, no. 5, pp. 2810–2820, May

2021.

[7]   J. Stephan, L. Schmitt, and W. Fichter, “Linear parameter-varying

control for quadrotors in case of complete actuator loss,”   J. Guidance,

Control, Dyn. , vol. 41, pp. 2232–2246, 2018.

[8]   C. X. Ke, K. Y. Cai, and Q. Quan, “Uniform passive fault-tolerant

control of a quadcopter with one, two, or three rotor failure,”   IEEE

Trans. Robot. , vol. 39, no. 6, pp. 4297–4311, Dec. 2023.

[9]   Y. M. Zhang and J. Jiang, “Bibliographical review on reconfigurable

fault-tolerant control systems,”   Annu. Rev. Control , vol. 32, no. 2,

pp. 229–252, 2008.

[10]   V. Lippiello, F. Ruggiero, and D. Serra, “Emergency landing for a

quadrotor in case of a propeller failure: A PID based approach,”

in   Proc. IEEE Int. Symp. Safety, Secur. Rescue Robot. , 2014,

pp. 4782–4788.

[11]   A. Merheb, H. Noura, and F. Bateman, “Emergency control of AR

drone quadrotor UAV suffering a total loss of one rotor,”   IEEE/ASME

Trans. Mechatron. , vol. 22, no. 2, pp. 961–971, Apr. 2017.

[12]   X. Yu, S. C. Zhou, K. X. Guo, Y. M. Zhang, and L. Guo, “Integrated

reconfiguration mechanism for quadrotors with capability analysis

against rotor failure,”   J. Guidance, Control, Dyn. , vol. 46, no. 2,

pp. 401–409, 2023.

[13]   S. H. Sun, X. R. Wang, Q. P. Chu, and C. de Visser, “Incremental non-

linear fault-tolerant control of a quadrotor with complete loss of two

opposing rotors,”   IEEE Trans. Robot. , vol. 37, no. 1, pp. 116–130,

Feb. 2021.

[14]   S. H. Sun, G. Cioffi, C. de Visser, and D. Scaramuzza, “Autonomous

quadrotor flight despite rotor failure with onboard vision sensors:

Frames vs. events,”   IEEE Robot. Automat. Lett. , vol. 6, no. 2,

pp. 580–587, Apr. 2021.

[15]   C. X. Ke, K. Y. Cai, and Q. Quan, “Uniform fault-tolerant control

of a quadcopter with rotor failure,”   IEEE/ASME Trans. Mechatron. ,

vol. 28, no. 1, pp. 507–517, Feb. 2023.

[16]   M. W. Mueller and R. D’Andrea, “Stability and control of a quadro-

copter despite the complete loss of one, two, or three propellers,” in

Proc. IEEE Int. Conf. Robot. Automat. , 2014, pp. 45–52.

[17]   W. S. Liu, C. Liu, S. Sajedi, H. Su, X. Liang, and M. H. Zheng, “An

audio-based risky flight detection framework for quadrotors,”   IET

Cyber- Syst. Robot. , vol. 6, no. 1, 2024, Art. no. e12105.

[18]   M. O’Connell, J. Cho, M. Anderson, and S. J. Chung, “Learning-

based minimally-sensed fault-tolerant adaptive flight control,”   IEEE

Robot. Automat. Lett. , vol. 9, no. 6, pp. 5198–5205, Jun. 2024.

[19]   J. Mao, J. Yeom, S. Nair, and G. Loianno, “From propeller dam-

age estimation and adaptation to fault tolerant control: Enhancing

quadrotor resilience,”   IEEE Robot. Automat. Lett. , vol. 9, no. 5,

pp. 4297–4304, May 2024.

[20]   Y. Nam, K. Lee, H. S. Shin, and C. Kwon, “Fault tolerant motion

planning for a quadrotor subject to complete rotor failure,”   Aerosp.

Sci. Technol. , vol. 154, 2024, Art. no. 109529.

[21]   X. B. Zhou, M. Wang, C. Cui, Y. C. Wang, C. Xu, and F. Gao,

“Internal and external disturbances aware motion planning and con-

trol for quadrotors,”   IET Cyber- Syst. Robot. , vol. 6, no. 3, 2024,

Art. no. e12122.

[22]   Z. Liu and L. L. Cai, “Simultaneous planning and execution for safe

flight of quadrotors suffering one rotor loss and disturbance,”   IEEE

Trans. Aerosp. Electron. Syst. , vol. 59, no. 5, pp. 5731–5747, Oct.

2023.

[23]   A. Chamseddine, Y. M. Zhang, C. A. Rabbath, C. Join, and D. Theil-

liol, “Flatness-based trajectory planning/replanning for a quadro-

tor unmanned aerial vehicle,”   IEEE Trans. Aerosp. Electron. Syst. ,

vol. 48, no. 4, pp. 2832–2848, Oct. 2012.

[24]   H. J. Li, H. K. Wang, C. Feng, F. Gao, B. Y. Zhou, and S. J.

Shen, “Autotrans: A complete planning and control framework for

autonomous UAV payload transportation,”   IEEE Robot. Automat.

Lett. , vol. 8, no. 10, pp. 6859–6866, Oct. 2023.

[25]   L. Q. Wang, H. Xu, Y. C. Zhang, and S. J. Shen, “Neither fast nor

slow: How to fly through narrow tunnels,”   IEEE Robot. Automat.

Lett. , vol. 7, no. 2, pp. 5489–5496, Apr. 2022.

[26]   Y. W. Wu, Z. M. Ding, C. Xu, and F. Gao, “External forces resilient

safe motion planning for quadrotor,”   IEEE Robot. Automat. Lett. ,

vol. 6, no. 4, pp. 8506–8513, Oct. 2021.

[27]   G. Y. Shi, W. Hönig, X. C. Shi, Y. S. Yue, and S. J. Chung,

“Neural-swarm2: Planning and control of heterogeneous multirotor

swarms using learned interactions,”   IEEE Trans. Robot. , vol. 38,

no. 2, pp. 1063–1079, Apr. 2022.

[28]   N. Chen et al., “A self-rotating, single-actuated UAV with extended

sensor field of view for autonomous navigation,”   Sci. Robot. , vol. 8,

no. 76, 2023, Art. no. eade4538.

[29]   MAVROS Contributors, “MAVROS (MAVLink extendable commu-

nication node for ROS),” GitHub repository. [Online]. Available:

https://github.com/mavlink/mavros

[30]   W. Xu, Y. X. Cai, D. J. He, J. R. Lin, and F. Zhang, “FAST-LIO2:

Fast direct LiDAR-inertial odometry,”   IEEE Trans. Robot. , vol. 38,

no. 4, pp. 2053–2073, Aug. 2022.

[31]   D. Brescianini and R. D’Andrea, “Tilt-prioritized quadrocopter at-

titude control,”   IEEE Trans. Control Syst. Technol. , vol. 28, no. 2,

pp. 376–387, Mar. 2020.

[32]   B. Y. Zhou, F. Gao, L. Q. Wang, C. H. Liu, and S. J. Shen, “Robust and

efficient quadrotor trajectory generation for fast autonomous flight,”

IEEE Robot. Automat. Lett. , vol. 4, no. 4, pp. 3529–3536, Oct. 2019.

[33]   X. Zhou, Z. P. Wang, H. K. Ye, C. Xu, and F. Gao, “EGO-planner:

An ESDF-free gradient-based local planner for quadrotors,”   IEEE

Robot. Automat. Lett. , vol. 6, no. 2, pp. 478–485, Apr. 2021.

[34]   Y. Ren et al., “Safety-assured high-speed navigation for MAVs,”   Sci.

Robot. , vol. 10, no. 98, 2025, Art. no. eado6187.

[35]   D. C. Liu and J. Nocedal, “On the limited memory BFGS method

for large scale optimization,”   Math. Programm. , vol. 45, no. 1,

pp. 503–528, 1989.

[36]   B. Houska, H. J. Ferreau, and M. Diehl, “Acado toolkit—An open-

source framework for automatic control and dynamic optimization,”

Opt. Control Appl. Methods , vol. 32, no. 3, pp. 298–312, 2011.

[37]   H. J. Ferreau, C. Kirches, A. Potschka, H. G. Bock, and M. Diehl,

“QPOASES: A parametric active-set algorithm for quadratic pro-

gramming,”   Math. Program. Comput. , vol. 6, pp. 327–363, 2014.

[38]   NOKOV Science & Technology Co., Ltd., “Nokov optical motion

capture system,” 2022. [Online]. Available: https://en.nokov.com/

Xiaobin Zhou   received the B.S. degree in me-

chanical engineering from Northeastern Univer-

sity, Shenyang, China, in 2015, and the Ph.D.

degree in mechanical engineering from Hunan

University, Changsha, China, in 2021.

From 2018 to 2021, he was a Visiting Stu-

dent with Concordia University, Montreal, QC,

Canada, and Beihang University, Beijing, China.

From 2021 to 2022, he was an Engineer with

XPeng AeroHT. From 2022 to 2025, he was a

Postdoctoral Fellow with Zhejiang University.

He is currently an Assistant Professor with the School of Robotics and

Automation, Nanjing University, China. His research interests include

aerial robot design, autonomous navigation, and multirobot systems.

6382   IEEE TRANSACTIONS ON AEROSPACE AND ELECTRONIC SYSTEMS   VOL. 62   2026

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 12 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-12.png>)

## 第 13 页

Miao Wang   received the Ph.D. degree in cyber

science and engineering from Southeast Univer-

sity, Nanjing, China, in 2023.

He then conducted postdoctoral research with

Zhejiang University, focusing on path planning

and swarm control. He is currently an Asso-

ciate Research Fellow with Nanjing University,

Nanjing. His research interests include UAV

structural design, trajectory/path planning, and

swarm intelligence and control, aiming to im-

prove the efficiency and reliability of unmanned

aerial systems through innovative design and control strategies.

Chengao Li   received the B.Eng. degree in

aerospace engineering from the University of

Nottingham Ningbo China, Ningbo, China, in

2024. He is currently working toward the M.Phil.

degree in aeronautical and aviation engineering

with the Department of Aeronautical and Avia-

tion Engineering, The Hong Kong Polytechnic

University, Hong Kong.

In 2024, he was a Research Assistant with

Zhejiang University, Hangzhou, China. His re-

search   interests   include   aerial   robotics,   au-

tonomous systems, and aviation engineering.

Can Cui   received the B.S. degree in control sci-

ence and engineering from Zhejiang University,

Hangzhou, China, in 2012, and the M.Sc. de-

gree in computer science from The University of

Hong Kong, Hong Kong, in 2014. He is currently

working toward the Ph.D. degree in control sci-

ence and engineering with the College of Control

Science and Engineering, Zhejiang University.

He is currently a Researcher with the Huzhou

Institute of Zhejiang University, Huzhou, and he

is also the CEO of Ningbo Novation Technology

Comapny, Ltd. His research interests include aerial robotics, autonomous

navigation, and simulation systems.

Ruibin   Zhang   received   the   B.S.   degree

in   mechatronics   from   Zhejiang   University,

Hangzhou, China, in 2021, where he is currently

working toward the Ph.D. degree in automation

under the supervision of Fei Gao, with the FAST

Lab, Zhejiang University.

His research interests include environmental

perception, motion planning, and autonomous

navigation for mobile robots.

Yongchao Wang   received the Ph.D. degree in

aircraft design from Beihang University, Bei-

jing, China, in 2021.

He is a Postdoctoral Fellow with the School

of Aeronautic Science and Engineering, Bei-

hang University. His research interests include

the trajectory planning and control for the mul-

tiple quadcopter aerial transportation system,

multi-UAV cooperative decision-making, and

reinforcement learning.

Chao Xu   received the Ph.D. degree in mechan-

ical engineering from Lehigh University, Beth-

lehem, PA, USA, in 2010.

He is currently an Associate Dean and a Pro-

fessor with the College of Control Science and

Engineering, Zhejiang University, Hangzhou,

China. He is the inaugural Dean with ZJU

Huzhou Institute, Hangzhou, as well as plays

the role of the Managing Editor for   IET Cyber-

Systems & Robotics . He has authored or coau-

thored more than 100 papers in international

journals, including   Science Robotics ,   Nature Machine Intelligence , etc. His

research interests include flying robotics and control-theoretic learning.

Fei Gao   received the Ph.D. degree in electronic

and computer engineering from the Hong Kong

University of Science and Technology, Hong

Kong, in 2019.

He is currently a tenured Associate Professor

with the Department of Control Science and

Engineering, Zhejiang University, Hangzhou,

China. He is also the Founder of Differential

Robotics Ltd. His research interests include

aerial   robots,   autonomous   navigation,motion

planning,   optimization,   and   localization   and

mapping.

ZHOU ET AL.: ROTOR-FAILURE-AWARE QUADROTORS FLIGHT IN UNKNOWN ENVIRONMENTS   6383

Authorized licensed use limited to: Harbin Institute of Technology. Downloaded on December 07,2026 at 10:24:13 UTC from IEEE Xplore. Restrictions apply.

![第 13 页页面图像](<assets/Rotor-Failure-Aware_Quadrotors_Flight_in_Unknown_Environments-8f1a6fae-images-page-13.png>)