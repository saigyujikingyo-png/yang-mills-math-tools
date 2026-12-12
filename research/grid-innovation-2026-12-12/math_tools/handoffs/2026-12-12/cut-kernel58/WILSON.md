# 只用正耦合 Wilson 闭走线的时间齐次反例

本稿在 [THERMAL](THERMAL.md) 的证明上去除任意光滑空间势这一自由度。使用一个顶点的十条自环，所有电面均取单位 Wilson 耦合，磁作用只含两类正耦合 Wilson 闭走线，每步完全相同。两条真实半弧、固定半迹时间差源以及其任意窄的正能量带投影仍可同时满足
\[
       \|h\|_2\asymp1,\qquad
       D_n(h)=\langle h,(1-P_n^2)h\rangle\asymp a,\qquad
       Q_n(h)=\beta^{-1}\|\nabla P_n h\|_2^2\gtrsim\sqrt\beta\,a .       \tag{W1}
\]
磁耦合可随截止趋于固定值，也可固定磁耦合并选择满足同一主阶的 \(\beta(a)\)。这里的 \(P_n\) 总是这个有限热圆的真实双片条件算子。模型含自环、长绕行及不同强度的磁耦合，不能代替四维各向同性超立方格的基本磁面。以下给出增加这些规范约束后所需的全部修改。

## 1　图、作用与角变量

置 \(m=10\)。每个时刻一个顶点，\(m\) 条空间自环取值 \(U_i\in SU(2)\)，相邻时刻由一条时间键 \(g\) 连接，按 Haar 积分。记
\[
   \theta_i=\arccos\operatorname{Re}U_i,\qquad
   x_i=\pi/2-\theta_i,\qquad
   U_i=(\sin x_i,\cos x_i\,\omega_i),\quad \omega_i\in S^2 .
\]
每个时间步电作用为 \(\sum_i(1-U_i\cdot g U'_i g^{-1})\)。空间势取
\[
 \begin{split}
  W_b(U)&=K\sum_{i=1}^m(1-\cos12\theta_i)
         +\frac b{45}\sum_{i<j}(1-\cos3\theta_i\cos3\theta_j),\\
  K&=10^{22},\qquad  b\in[0.006,0.020].
 \end{split}                                                         \tag{W2}
\]
全作用为 \(\beta\) 乘所有电项、磁项之和。第一项就是自环绕十二次。由四元数实部乘法，
\[
   1-\cos3\theta_i\cos3\theta_j
      =\tfrac12\sum_{\pm}(1-\operatorname{Re}(U_i^3 U_j^{\pm3})).
\]
故 (W2) 是正系数闭走线作用，且完整顶点规范不变。它还有自环置换对称性及所有 \(U_i\) 同时变号的对称性。

用 \(M=e^{-\beta W_b/2}\) 夹住原电核，记不积分时间键即固定 \(g=1\) 的算子为 \(T_{\rm raw}\)。时间键积分即在一端投影到所有自环同时共轭不变的子空间，此投影与 \(T_{\rm raw}\) 对易，记投影后的转移为 \(T_{\rm g}\)。只读 \(x\) 的子空间下称径向子空间，它同时约化这两个算子。取各球方向均值并将两端 Haar 角度密度的平方根吸入核，得到与 [THERMAL (12)](THERMAL.md) 相同的 \(m\) 维径向转移
\[
        T=M L_\beta M,\qquad
        L_\beta(x,y)=e^{-\beta E(x,y)}
                     \prod_{i=1}^{m}(1-e^{-2\beta\cos x_i\cos y_i}),
        \qquad E(x,y)=\sum_i(1-\cos(x_i-y_i)).
\]
这里及下文忽略全算子共同的正标量，在比较本征值时使用同一标量。径向的 \(\Lambda,\psi,\alpha=M\psi,B=L_\beta\alpha,P,\pi\) 沿用 THERMAL 第 1 节。非径向部分与真实半弧在第 5 节处理。

## 2　全部势阱及离散路径的严格费用差

令 \(z\in\{0,1,\ldots,6\}^m\)，\(x_z=(3\mathbf1-z)\pi/6\)，\(I_z\) 为以 \(x_z\) 为心、半径 \(\varepsilon=10^{-10}\) 的闭欧氏球与角度方盒之交。写 \(W_z=W_b(x_z)\)，\(E_{zw}=E(x_z,x_w)\)。设
\[
        a_+=2\mathbf1,\qquad a_-=4\mathbf1,\qquad c=3\mathbf1,\qquad
        d=1-\cos(\pi/6).
\]
两个主井为 \(I_{a_\pm}\)，中心井为 \(I_c\)。中心费用 \(W_c=b\)，两个主井费用均为零。球外 \(W_b\ge100\)，因为到最近离散点各坐标的偏差 \(\xi_i\) 至多 \(\pi/12\)，且
\(1-\cos(12\xi_i)\ge 288\,\xi_i^2/\pi^2\)。在相应球内有
\[
   W_b(x)\ge W_z-10^{-10},\qquad
   |E(x,y)-E_{zw}|\le10^{-9},\qquad
   100 K I\le\nabla^2 W_b(x)\le200 K I .                            \tag{W3}
\]
第一式用 \(K\) 项非负及配对项各坐标一阶导至多 \(27b/45\)，第二式用电作用每坐标一阶导至多一，第三式用 \(144K\cos(12\xi_i)\) 及配对项有界的二阶导。主井与中心的梯度均为零。

对相邻节点各不同的离散路径 \(z_0,\ldots,z_l\)，定义费用
\[
       \mathscr A=\sum_{j=1}^l(E_{z_{j-1},z_j}+W_{z_j}).
\]
从 \(a_+\) 到 \(a_-\) 的最小费用及唯一实现该费用的路径是
\[
        2md+b,\qquad a_+\longrightarrow c\longrightarrow a_- .
\]
任何其他路径的费用至少多出
\[
                         \Delta=0.006/45>10^{-4}.                   \tag{W4}
\]
从 \(a_\pm\) 到 \(c\) 也有同样的严格费用差，唯一最优为直接一步，费用 \(md+b\)。

证明如下。对 \(k=0,\ldots,6\)，
\[
       1-\cos(k\pi/6)\ge k d+(\sqrt3-3/2)1_{\{k\ge2\}} .
\]
逐项代入即可。每个坐标从 2 到 4 要付至少 \(2d\)，若越步至少再付 \(\sqrt3-3/2>0.23\)，若有回退至少再付 \(2d>0.26\)。这些代价已超过 \(b+\Delta\)。故只须分析各坐标依次走 \(2,3,4\)，允许在其中任一取值等待。此时 \(\cos(3\theta_i)\) 依次为 \(-1,0,1\)。每一对坐标在中间时刻至少有一次乘积为零，支付 \(b/45\)。若某一坐标多停一次 3，或者两坐标到达 3 的时刻不同，至少一对要多付 \(b/45\)。不发生这两种情形时，所有坐标同时到 3，且只占一个时刻。相邻节点不同即强制上述两步路径。对于从主井到中心的路径，同一逐坐标论证排除越步及回退，最后一步中心势固定为 \(b\)，若错开则至少还有一个中间时刻出现零乘积。

令 \(D_\pm(z)\) 为相应主井到 \(z\) 的最小费用，\(D(z)=\min(D_+(z),D_-(z))\)，起点费用为零。因每次不同节点间电费至少为 \(d\)，最短路径存在。若 \(z\ne c\)，给 \(I_z\) 标上一个使 \(D\) 最小的主井符号。平手时对 \(z\) 与 \(6\mathbf1-z\) 成对选相反符号，因 \(c\) 是唯一自反节点，这样可行。中心井用
\[
            v_0=\mathbf1/\sqrt m,\qquad r=x\cdot v_0,\qquad
            s(x)=\operatorname{sgn}r .
\]
其余井取所标符号，球外也用 \(\operatorname{sgn}r\)。于是 \(s\) 总体反演奇，径向二范数为一。所用符号仅作 Rayleigh 试函数，最终输入仍是固定环迹源。

## 3　径向谱隙与非主井质量

各 \(I_z\) 上的径向转移单独压缩成块。若 \(W_z>0\)，则至少有一个配对项非零，\(W_z\ge\Delta\)。由 (W3) 该块范数指数小。若 \(W_z=0\)，各 \(\cos(3\theta_i)\) 都等于同一个正一或负一，因而所有坐标均为偶数节点。两主井之外的这类井至少有一个坐标在角度方盒端点。所有零费用井的 Hessian 都等于
\[
                       H I,\qquad H=144K+9(m-1)b/45 .
\]
在 \(u=\sqrt\beta(x-x_z)\) 的酉缩放下，\(\beta^{m/2}\) 乘这些块收敛到高斯核，内域每一坐标的核为
\[
                  \exp[-H(u^2+v^2)/4-(u-v)^2/2].
\]
端点坐标改用向内的半轴坐标，并多出因子 \(1-e^{-2uv}\)。该收敛是 Hilbert–Schmidt 收敛，由 (W3) 的高斯支配和逐点极限得到，参数变化时沿任意 \(b\to b_0\) 子列取相应 \(H\)。端点块的范数严格小于主井极限范数。将其非负主向量延零到整空间，去掉压低因子即可严格提高 Rayleigh 商。单个主井极限的正核紧性与最大本征值单重性同 THERMAL 第 2 节。不同井间的块至多 \(C e^{-\beta(d-10^{-9})}\)，与球外相接的块至多 \(C e^{-50\beta}\)。节点虽多，数目固定，以此得到一致结论
\[
 \Lambda\asymp\beta^{-m/2},\qquad
 \operatorname{spec}(T/\Lambda)=\{1,p\}\cup\Sigma,\quad
          p\to1,\quad \Sigma\subset[0,\rho],\quad\rho<1.             \tag{W5}
\]
压去两主井后的算子范数亦至多 \(\rho<1\)，必要时放大 \(\rho\)。第二本征函数写成 \(\psi e\)，它总体反演奇，符号朝向正主井。正本征函数在 \(I_{a_+}\) 上与该块归一正向量 \(\widehat\psi_+\) 的某个倍数 \(a_\beta\widehat\psi_+\) 之差有二范数 \(O(e^{-0.1\beta})\)，\(a_\beta\to1/\sqrt2\)。这是在该向量正交补上用单井谱隙及块间上界解本征方程。负主井由对称性得到。

还需比统一块间界更细的路径估计。令 \(\tau=10^{-6}\)。对所有节点有
\[
        \|\alpha\|_{L^2(I_z)}
        \le C\beta^C \exp[-\beta(\min(D(z),6)-\tau)] .              \tag{W6}
\]
为证之，置 \(r_z=\|\psi\|_{L^2(I_z)}\)，主井用 \(r_z\le1\)，球外用 \(C\beta^{m/2}e^{-50\beta}\)。对其他节点，按 (W5) 之前的逐块严格隙，将 \(\Lambda-T_{zz}\) 求逆，得
\[
 r_z\le C\beta^{m/2}\!\left[
    e^{-50\beta}
      +\sum_{w\ne z} e^{-\beta(E_{zw}+(W_z+W_w)/2-10^{-8})}\, r_w
                        \right] .
\]
至多展开 64 次，遇主井或球外即停。未停项付至少 \(64(d-10^{-8})>6\)。从主井反读一条已停路径，再乘终点 \(M\) 从 \(r_z\) 转至 \(\|\alpha\|_{I_z}\)，总费用正是路径费用，指数误差不超过 \(64\cdot10^{-8}+10^{-10}<\tau\)。有限个系数及路径数并入固定常数，得 (W6)。


## 4　中心薄层、频率及固定耦合

记 \(B_\pm(x)\) 为 \(B(x)\) 中主井 \(I_{a_\pm}\) 的贡献。在 \(x\in I_c\) 上有
\[
 \begin{split}
 B(x)&=(B_+(x)+B_-(x))(1+O(e^{-c_0\beta})),\qquad B_-(x)=B_+(-x),\\
 c_1\beta^{-m/4}e^{-\beta(md+10^{-8})}
    &\le B_\pm(x)\le C_1\beta^{-m/4}e^{-\beta(md-10^{-8})}.          \tag{W7}
 \end{split}
\]
主井质量 \(\int_{I_{a_\pm}}\alpha\asymp\beta^{-m/4}\) 由单井缩放和正向量逼近得到，主井到中心的电费误差由 (W3) 控制。对非主节点 \(z\) 有
\[
             D(z)+E_{zc}\ge md+\Delta .
\]
若 \(z=c\)，则 \(D(c)=md+b\)。其余情形将到 \(z\) 的最短路接到 \(c\)，末端 \(W_c\) 两侧相消，再用 (W4)。故 (W6) 给非主井贡献相对于任一主项指数小。主井贡献中还可把 \(\psi\) 换为 \(a_\beta\widehat\psi_\pm\)，相对误差仍指数小。在 \(x\in I_{a_\pm}\) 上同号主井贡献至少为 \(c_1\beta^{-m/4}e^{-10^{-8}\beta}\)，其余项相对指数小。

令 \(r=x\cdot v_0\)。有 \(\ell_\beta\in[1,2]\)，使
\[
   \left|\log[B_\pm(x)/B_+(0)]\mp\ell_\beta\beta r\right|
         \le 2\beta |x|^2+C e^{-c_0\beta}\qquad(x\in I_c).           \tag{W8}
\]
为核算维数，THERMAL 第 3 节迭代时取 \(-\nabla^2\log a_j\ge K\beta I\)。此时固定主井的后验方差迹上端为 \(m/((K-2)\beta)\)，故对数积分二阶导上端为 \(2\beta+4m\beta/(K-2)<3\beta\)。由 (W3) 可保持归纳。零点的一阶导方向由所有坐标置换不变性给出，系数在 \(\sqrt m\sin(\pi/6)\) 的 \(\sqrt m\varepsilon\) 邻域内。

定义 \(F_\beta=(\pi P)\{s(x)\ne s(y)\}\)。则
\[
 \begin{split}
 F_\beta &\asymp\Lambda^{-2}\beta^{-m/2}e^{-\beta b}B_+(0)^2
       \asymp \int_{I_c}\pi(dx)P(x,I_{a_+})P(x,I_{a_-}),\\
 c_2 e^{-\beta(2md+b+2\cdot10^{-8})}
      &\le F_\beta\le C_2 e^{-\beta(2md+b-2\cdot10^{-8})}.            \tag{W9}
 \end{split}
\]
先看两端节点 \(z,w\) 不涉及球外的异号事件。若都非中心，将到 \(z,w\) 的异号始发最短路径由电边 \(z,w\) 拼成从一主井到另一主井的路径。拼接费用为 \(D(z)+E_{zw}+D(w)\)，因为两端主井势为零。路径缺少最优两步的中心，或含有额外中间节点，故费用至少为 \(2md+b+\Delta\)。若一端为中心且另一端为非主节点，选反号主井直达中心的最短路，同一拼接也非最优。若两端均为中心，费用 \(2D(c)=2md+2b\)。这些项按 \(\pi(dx)P(x,dy)=\Lambda^{-1}\alpha(x)L_\beta(x,y)\alpha(y)\,dx\,dy\) 与 (W6) 积分，每项费用误差至多 \(3\tau\)，且若 \(D\) 截到 6 也远超所需。球外由平稳质量直接略去。剩下的主井与中心互达项，在 \(I_c\cap\{r>0\}\) 到负主井方向恰等于
\[
        \Lambda^{-2}\int_{I_c,\ r>0}e^{-\beta W_b(x)} B(x)B_-(x)\,dx .
\]
用 \(50K|x|^2\le W_b(x)-b\le100K|x|^2\)、(W7)、(W8) 做高斯积分，即得 (W9) 中第一式。条件概率积对应直接积分 \(B_+B_-\)，如 THERMAL (17)。取
\[
       \mathcal B_\beta=
       \{|r|\le1/\beta,\ |x-rv_0|\le1/\sqrt{K\beta}\} .
\]
其体积为固定常数乘 \(\beta^{-(m+1)/2}\)。故
\[
     \pi(\mathcal B_\beta)\asymp F_\beta/\sqrt\beta,\qquad
     \inf_{\mathcal B_\beta}P(x,I_{a_\pm})\ge c_3,\qquad
     \sup_{\mathcal B_\beta}P(x,(I_{a_+}\cup I_{a_-})^c)
                                             \le C_3 e^{-c_0\beta}.  \tag{W10}
\]

按 (W5) 及奇试函数 \(s\)，\(\|e-s\|_2^2\lesssim F_\beta,\ 1-p\le2F_\beta\)。主井的密度二范数至多 \(C/B(x)\)，与 THERMAL (19) 相同。故 \(e=\pm1+O(e^{-c_0\beta})\) 在主井上一致成立。由 (W9) 的条件方差下界，\(1-p\asymp F_\beta\)。还有 \(\|e\|_\infty\le1+Ce^{-c_0\beta}\)。事实上写 \(w(x)=\prod_i\cos x_i\)，则 \(L_\beta(x,y)\le (2\beta)^m w(x)\)，而 \(y\in I_{a_+}\) 时 \(L_\beta(x,y)\ge c_4 w(x)e^{-2m\beta}\)。因而全域单步密度二范数至多 \(Ce^{C\beta}\)。从任意点连续 \(N\) 步避开主井的概率至多 \(Ce^{C\beta}\rho^{N-1}\)，由 (W5) 的主井外压缩隙得到。此处取 \(N=\lceil C'\beta\rceil\)，常数足够大时未到达概率指数小，且 \(p^{-N}=1+O(e^{-c_0\beta})\)。按 THERMAL 第 4 节的停止论证得所称上确界，必要时缩小 \(c_0>0\)。

因
\[
  2md=2.6794919243\ldots,\qquad \gamma=3\pi^2/11=2.6917102912\ldots,
\]
(W9) 的两个 \(b\) 端点夹住所需尺度。故给定 \(\beta/\log(1/a)\to1/\gamma\) 和 \(g_0>0\)，可由连续性选 \(b=b_\beta\) 使 \(p=e^{-g_0a}\)。也可固定 \(b\) 而选 \(\beta(a)\)。为此把 THERMAL 第 9 节的 (32) 换为
\[
      H_b(x)=\min_{y\in I_{a_+}}\big(E(x,y)+W_b(y)+H_b(y)\big),\qquad
                       H_b(x_{a_+})=0 .
\]
同样的正井限制算子极限及路径证明适用，因 \(W_b(y)\ge50K|y-x_{a_+}|^2\)。沿任意 \(b_j\to b\) 做该论证即给连续性和极限的一致性。令 \(h_b=H_b(0)\)，则 \(md-10^{-8}\le h_b\le md\)，且 \(h_b\) 对 \(b\) 非减，由路径下确界及磁配对项非负得到。按 (W9) 和主井逼近，
\[
             -\beta^{-1}\log(1-p)=2h_b+b+o(1).
\]
故方程 \(2h_b+b=\gamma\) 有唯一根 \(b_*\)，所有上述 \(b_\beta\to b_*\)。固定该根时，选 \(\beta\) 实现 \(p=e^{-g_0a}\) 可沿用 THERMAL 第 9 节的两端连续性证明。

## 5　控制共用时间键留下的角向自由度

这里有一个与两顶点模型不同之处。时间键 \(g\) 只投影到同时共轭不变子空间，未消掉所有非径向分量。以下在原群上处理它们，既不把真实半弧直接换为径向核，也不假定非径向有固定谱隙。

固定一对角度 \(x,y\)，原电步在虚部方向上的条件核是 \(m\) 个独立的球面核
\[
     C_u(\omega,d\nu)=\frac{e^{u\,\omega\cdot\nu}}{\sinh(u)/u}
                    \frac{d\nu}{4\pi},\qquad u=\beta\cos x_i\cos y_i .
\]
\(u=0\) 时取连续值。该核在球面均值为零的子空间范数至多 \(1-c/(1+u)\)。给出直接证明。取两个独立均匀球面点，沿唯一短测地线分成 \(N=\lceil\pi\sqrt{1+u}\rceil\) 段。每段的两端联合律相同，因为旋转不变且夹角是原夹角的 \(1/N\)。相对独立均匀两点的密度为
\[
        \frac{N\sin(N\varphi)}{\sin\varphi}
                      1_{\{0\le\varphi\le\pi/N\}}\le N^2 .
\]
这来自原夹角密度 \(\sin\varphi/2\)，上端用 \(|\sin(N\varphi)|\le N|\sin\varphi|\)。在这段角度范围 \(e^{u\cos\varphi}/(\sinh(u)/u)\ge c(1+u)\)，因为 \(u(1-\cos\varphi)\le1/2\)。故每段联合律被常数倍球面核联合律支配。将函数差逐段相加并用 Cauchy 不等式，得
\[
              \operatorname{Var}(f)\le C N^2\langle f,(1-C_u)f\rangle.
\]
张量指数展开给 \(C_u\ge0\)，由此得范数断言。

在各球上分别分解为常数与常数正交补，乘积球上总均值为零的限制范数至多 \(1-c/(1+\beta)\)。因此若原群函数在几乎每个 \(x\) 上的方向均值为零，逐 \(x\) 取方向二范数，再用径向正核支配，有
\[
  \|T_{\rm raw}\|_{\rm 非径向},\ \|T_{\rm g}\|_{\rm 非径向}
                     \le \Lambda(1-c/(1+\beta)).
\]
这里 \(\Lambda\) 按原群同一标量归一。两个算子的正主向量相同，归一正主向量记 \(\Psi\)，满足 \(\psi(x)=C_m w(x)\Psi(x)\)。记 \(\pi_{\rm g}=\Psi^2dU\)，将 \(T_{\rm raw}\) 以 \(\Psi\) 变成平稳单步算子 \(P_{\rm raw}\)，同理有 \(P_{\rm g}\)。两者的径向条件律均是 \(P\)。全域单步密度相对 \(\pi_{\rm g}\) 的二范数至多 \(Ce^{C\beta}\)，由第 4 节径向密度界及每个 \(C_u\) 的密度上界 \(C(1+\beta)\) 得到，时间键平均保留此上端。

于是对 \(T_{\rm g}\) 的任意 \(l\ge2\) 及原群端点 \(U,V\)，首尾各用一次二范数界，中间用谱隙，得到
\[
 k_l(U,V)=\frac{T_{\rm g}^{\,l}(U,V)}
                 {\Lambda^l\Psi(U)\Psi(V)}
       =1+p^l e(x)e(y)+O\!\left(e^{C\beta}
                   (1-c/(1+\beta))^{l-2}\right).                    \tag{W11}
\]
取任一固定正物理长度的弧，余量一致小于任意 \(a^N\)。这一结论不需要对角向本征函数作逐项求和。


## 6　真实双片、固定真源及单一本征窄带

沿用 THERMAL 第 5 节的热圆，\(L=R/a\) 为四的倍数，\(n=L/2-1\)，\(g_0R\ge10,\ R>16\)。以下 \(X,Y\) 均为两端点的**完整原群变量**。先将外端两片以各自跨缝的时间键同时共轭到内片标架，因弧核 \(T_{\rm g}^n\) 对各端独立的整组共轭不变，该变换不改变弧权。两臂的先验完全相同，均为 \(M T_{\rm g}^n M\)，缝上使用两份没有再投影的原电核。于是两端真条件算子 \(P_n\) 自伴非负，真实联合律 \(\mu_n\) 相对于两份独立 \(\pi_{\rm g} P_{\rm raw}\) 的乘积 \(\mu_*\) 有精确密度比
\[
                \frac{d\mu_n}{d\mu_*}=
         \frac{k_n(X)k_n(Y)}{E_{\mu_*}[k_n(X)k_n(Y)]}.               \tag{W12}
\]
这里 \(k_n(X)\) 指同一内弧两个端点代入 (W11)。记 \(x_0,x_n\) 为 \(X\) 的角度，写 \(e_0=e(x_0),e_n=e(x_n),t=p^n\)。由 (W11) 有
\[
            k_n(X)=\kappa(X)+O_N(a^N),\qquad
            \kappa(X)=1+t e_0e_n,\qquad 3/4\le k_n,\kappa\le5/4
\]
对所有固定 \(N\) 一致成立。故 (W12) 的联合律和边缘 \(\pi_n\) 与相应独立律的比值仍在 \([1/3,3]\)。另记把 (W12) 中两项 \(k_n\) 均换为 \(\kappa\) 后归一化的辅助律为 \(\widetilde\mu_n\)，算子为 \(\widetilde P_n\)。真实与辅助的联合、边缘、条件密度比均为 \(1+O_N(a^N)\)。

取固定的真空间源 \(u(U)=m^{-1}\sum_i\operatorname{Re}U_i\)，或只取第一自环的实部。对时刻 \(l_i a\to d_i,\ d_1=1,\ d_2=2\) 的源差 \(U^{\rm src}=u(U_{l_1})-u(U_{l_2})\)，记 \(f=E[U^{\rm src}\mid X]\)。则 \(P_n f(Y)=E[U^{\rm src}\mid Y]\)。插入 (W11) 于两段弧的条件积分，得到
\[
  f(X)=m_\beta\frac{A e_0-B'e_n}{1+t e_0e_n}+O_N(a^N),\qquad
  A=p^{l_1}-p^{l_2},\quad B'=p^{n-l_2}-p^{n-l_1},
  \qquad m_\beta=\langle e,u\rangle_{\pi_{\rm g}}\gtrsim1 .          \tag{W13}
\]
因为主井内 \(u=\pm1/2+O(\varepsilon)\)，两主井总质量趋一，且 \(e,u\) 均为奇。其余估计与 THERMAL (23) 相同，\(A-B'\) 及 \(A+B'\) 均有严格正下界。

在总体反演奇、交换弧端点符号为 \(\sigma=\pm1\) 的扇区，\(P_{\rm raw}\otimes P_{\rm raw}\) 有唯一慢方向 \(e_0+\sigma e_n\)，对应本征值 \(p\)，其余谱至多 \(1-c/(1+\beta)\)，由 (W5) 和球面核估计得到。对 \(P_n\) 作相同扇区的 Dirichlet 比较，极小极大值的比值界均为九。故每个扇区只有一个 \(1-\lambda=O(a)\) 的方向，其余方向 \(1-\lambda\ge c'/(1+\beta)\)。

定义
\[
       V_\sigma=(e_0+\sigma e_n)/\kappa(X),\qquad
       q_\sigma=p(1+\sigma t)/(1+\sigma tp^2).
\]
辅助算子在这些径向模板上的作用是
\[
     \widetilde P_n V_\sigma
             =\frac{p(e_0+\sigma e_n)}{1+t p^2e_0 e_n}.
\]
真实条件律比较及模板有界性给一致的 \(O_N(a^N)\) 误差。用 \(\|e-s\|_2=O(\sqrt a)\)、\(s^2=1\)，完全照 THERMAL (27) 得
\[
          \|(P_n-q_\sigma)V_\sigma\|_2=O(a^{3/2}),\qquad
          \|(P_n-q_\sigma)V_\sigma\|_\infty=O(a).
\]
令 \(v_\sigma\) 为模板在上述唯一慢方向上的正交投影，真本征值为 \(\lambda_\sigma\)。余谱此时只隔开 \(c'/(1+\beta)\)，故
\[
      \|v_\sigma-V_\sigma\|_2=O(\beta a^{3/2}),\qquad
      \lambda_\sigma=q_\sigma+O(a^{3/2}),\qquad
      \|v_\sigma\|_2\asymp1 .                                       \tag{W14}
\]
还有 \(\|v_\sigma-V_\sigma\|_\infty=O(\beta^2 a)\)。确实令 \(w=V_\sigma-v_\sigma\)，则 \(w=\lambda_\sigma^{-1}P_n w+O(a)\) 一致成立。由全域单步密度界和 (W12)，
\[
       \|P_n^j w\|_\infty\le C e^{C\beta}
                 (1-c'/(1+\beta))^{j-1}\|w\|_2 .
\]
取 \(j=\lceil C'\beta^2\rceil\)，\(C'\) 充分大时右端小于 \(a\)，而 \(\lambda_\sigma^{-j}=1+o(1)\)。将单步等式迭代 \(j\) 次即得上确界。

由 (W14)，能量极限仍为
\[
       \lim\frac{-\log\lambda_+}{a}=g_0\tanh(g_0R/4),\qquad
       \lim\frac{-\log\lambda_-}{a}=g_0\coth(g_0R/4).                \tag{W15}
\]
因此给定非零目标 \(g_*\)，按 THERMAL 第 7 节选 \(R>\max(16,20/g_*)\) 及 \(g_0\in(g_*/2,g_*)\) 使第二个极限等于 \(g_*\)。对任意包含 \(g_*\) 的开带，取其中更窄的固定区间，含第二个极限且排除第一个。由 (W13)、(W14)，将同一真预测 \(f\) 投影到该物理带得到 \(v_-\) 的标量倍数，标量绝对值有统一正下界。若只要求 \(0<-\log\lambda/a\le g\)，可改取 \(g_0=g/1000\) 且 \(g_0R\ge10\)，此时两向量均保留，整个低频投影与 (W13) 主项的二范数差为 \(O(\beta a^{3/2})\)。对这些方向 \(D_n\asymp a\) 由本征值及投影范数得到。原 \(f\) 的 \(D_n\) 上端按 (W12)、(W13) 的 Lipschitz 估计同 THERMAL (25)，下端用任一慢投影。

## 7　原群梯度与薄层费用

最后需要排除微分放大 (W11) 的小余量。无需对该式求导。对任意原群函数 \(v\)，在 \(X\) 某一自环的单位切向量 \(h\) 上，真实及辅助条件算子都满足
\[
        \partial_h P_n v(X)
              =\beta\,\operatorname{Cov}_{Y\mid X}(v(Y),h\cdot U'_i).
\]
这里 \(U'_i\) 是同一缝的对应外端自环，辅助式用辅助条件律。原群乘积空间上 \(\sum_i |U'_i|^2=2m\)，对两缝合计，故
\[
 \begin{split}
       \beta^{-1}\|\nabla P_n z\|_2^2 &\le 2m\beta\|z\|_2^2,\\
       \|\nabla(P_n-\widetilde P_n)v\|_\infty
                      &\le C_N\beta a^N\|v\|_\infty .
 \end{split}                                                         \tag{W16}
\]
第二行仅用条件密度比的一致误差，不涉及弧核导数。于是 (W14) 的二范数误差在梯度平方费用上只需 \(O(\beta^3a^3)\)，而 (W13) 的有界模板可在辅助律上直接求梯度。

辅助律的模板条件均值只读角变量。对 \(X\) 满足 \(x_0\in\mathcal B_\beta,\ x_n\in I_{a_+}\)，(W10)、(W12) 给边缘质量至少 \(c F_\beta/\sqrt\beta\)。在此集合，给定 \(X\) 的 \(Y\) 有两种分支
\[
       y_0\in I_{a_\pm},\qquad y_n\in I_{a_+}.
\]
二者条件概率均有严格正下界，余下概率指数小。沿 \(x_0\) 的单位角方向 \(v_0\) 求导，辅助条件均值的对数核导数除以 \(\beta\) 为
\[
          m^{-1/2}\sum_i\sin(y_{0,i}-x_{0,i})+O(1/\beta),
\]
这里和 THERMAL 第 6 节一样只需在条件协方差中使用，减去确定项不改变结果。两分支上分别大于 \(1\)、小于 \(-1\)，全域 \(y_0\) 上一致有界。模板 \(V_\sigma\) 在两分支上分别是将 \(e_0,e_n\) 换为 \((1,1),(-1,1)\) 的常数加指数小余量。两值之差有正下界，由 \((1-\sigma t e_n^2)/(1+t e_0 e_n)^2\gtrsim1\) 得到。对 (W13) 主项同理由 \(m_\beta(A+B't e_n^2)/(1+t e_0e_n)^2\gtrsim1\) 得到。因此条件协方差一致有正下界。径向梯度在原群上等于角度梯度的长度，按边缘质量积分得
\[
       \beta^{-1}\|\nabla\widetilde P_n V_\sigma\|_{L^2(\pi_n)}^2
                    \gtrsim \sqrt\beta F_\beta\asymp\sqrt\beta\,a .
\]
(W13) 主项同样成立。由 (W16) 及三角不等式即推出 (W1)，包括原真源预测、整低频投影及指定非零物理窄带内的单一本征投影。额外势阱已在 (W6)、(W9) 控制其过渡量，这里只需梯度下端，无须对每个额外势阱内的条件分支数作假设。

