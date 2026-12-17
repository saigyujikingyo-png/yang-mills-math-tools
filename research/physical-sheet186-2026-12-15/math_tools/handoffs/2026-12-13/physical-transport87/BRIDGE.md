# 三个物理时间步上的真条件相关，临界值为二分之一

取 [SLICE](SLICE.md) 的整片序列，间隔固定 \(a\)，可先取 \(a=1\)。取原空间三周期 \(R\) 和同长热圆，\(n=R/a\) 为整数，按 \(a d_N\) 个实际格步取片，始终保留原转移。此处的额外输入只检查四个时间点 \(0,a,2a,3a\)。

## 1　输入和正向结论

给相距三步的两端 \(A,B\)，中间两片的条件律为
\[
  \kappa_{A,B}(du,dv)=
     \frac{K(A,u)K(u,v)K(v,B)}{K^3(A,B)}\,du\,dv .
\]
端点按原圆真实边缘
\(Z_n^{-1}K^3(A,B)K^{n-3}(B,A)\,dA\,dB\) 平均。
设 \(0<c<1/2\)。用下式的有界读数缺额
\[
 \epsilon_{R,N}(c)=E_{A,B}
   \sup_{|g|,|h|\le1}
     \big[2|\operatorname{Cov}_{\kappa_{A,B}}(g(u),h(v))|
       -c\{\operatorname{Var}_{\kappa_{A,B}}g+
                                  \operatorname{Var}_{\kappa_{A,B}} h\}\big].
                                                                    \tag{J6}
\]
函数取实，端点内的上确界可各自取值。取单位球内可数稠密连续族即可使其可测。也可以对与端点任意相依的有界 Borel 测试写成统一积分上端。在已经给定两端的条件下再给外部其余片不改变中间律，这是原转移的精确桥性质。

**定理。** 下列任一输入足以给同一提取的全部物理支撑相
\[
          \boxed{\quad\Delta_\xi\ \ge\
                    a^{-1}\operatorname{arcosh}\frac1{2c}.\quad}    \tag{J7}
\]
* 对每个充分大的固定 \(R\)，有 \(\epsilon_{R,N}(c)\to0\)。允许每个周期各有其细化聚点。
* 更一般地，
\[
             R^6\log^3(2+R)\limsup_N\epsilon_{R,N}(c)
                         \longrightarrow0 .                       \tag{J8}
\]
第二项使用 [CLOCK](CLOCK.md) 的补充证明。若除了一组真实端点概率为 \(p\) 的例外，在别处两片最大相关都不超过 \(c\)，则 \(\epsilon\le2p\)。也能容忍因稀有片值本身才可达的很高相关，只需 (J6) 有界测试缺额小。没有假定任一组端点后的混合速度已有均匀上端。本页未验证十月轨迹的 (J8)。

## 2　一步梯度不等式

记 \(\ell_i(f)=\|Q_i f\|_2\)，\(\epsilon=\epsilon_{R,N}(c)\)，\(Q_i=1-E_i\)，对所有模至多一的 \(f\) 有
\[
 \begin{array}{rl}
    \ell_i(E_i f)&=0,\\
    \ell_i(E_j f)&\le\ell_i(f),\qquad j\notin\{i,i\pm1\},\\
    \ell_i(E_j f)&\le\ell_i(f)+c\ell_j(f)+C_c\sqrt\epsilon,
                                         \qquad j=i\pm1 .          \tag{J9}
 \end{array}
\]
前两行来自条件独立及投影。对相邻 \(i,j\)，记 \(E_{ij}\) 为给这两片以外全部片的投影，\(v=E_j f-E_{ij}f\)。给共同外部后，\(v\) 是 \(X_i\) 的中心化函数，\(E_i v\) 是 \(X_j\) 的中心化函数。将 \(v,E_i v/c\) 同除以 \(2/c\) 代入 (J6)，得到
\[
        \|E_i v\|^2 \le c^2\|v\|^2+4\epsilon/c .
\]
取 \(x=Q_i E_j f=Q_i v\)。由投影恒等式与 Cauchy，
\[
 \begin{split}
 \|Q_j x\|^2&=\|E_i v\|^2-\|E_j E_i v\|^2\\
       &\le\|E_i v\|^2(1-\|E_i v\|^2/\|v\|^2)
          \le c^2\|x\|^2+4\epsilon/c.
 \end{split}
\]
\(v=0\) 时无需除法。写 \(X=\|x\|,\ A=\ell_i(f),\ B=\ell_j(f)\)。用
\(X^2=\langle x,f-Q_j f\rangle\)
得 \(X^2\le XA+B\sqrt{c^2X^2+4\epsilon/c}\)。若 \(X>A+cB\)，则 \(B/X<1/c\)，有
\[
          (X-A-cB)^2\le X(X-A-cB)\le 2\epsilon/c^3 .
\]
故可取 \(C_c=\sqrt{2/c^3}\)。

同一投影还给两片一起删去时的估计
\[
      \|f-E_{ij}f\|\le C'_c(\ell_i(f)+\ell_j(f)+\sqrt\epsilon).
                                                                    \tag{J10}
\]
事实上 \((1-c^2)\|v\|^2\le\|Q_i v\|^2+4\epsilon/c\)，再用 (J9) 及 \(\|f-E_{ij}f\|\le\ell_j(f)+\|v\|\)。

## 3　圆上的逆矩阵

以 \({\cal A}\) 表示 \(n\) 个位置的最近邻邻接矩阵。令
\[
       P=n^{-1}\sum_i E_i,\qquad
       M=1-(1-c{\cal A})/n,\qquad \theta=1-2c.
\]
则 \(P\) 保幅，\(M\) 非负且每行和 \(1-\theta/n\)。迭代 (J9) 得逐坐标上端
\[
          \ell(P^k f)\le M^k\ell(f)
                         +(2C_c/\theta)\sqrt\epsilon\,\mathbf1 .
                                                                    \tag{J11}
\]
对 \(|F|,|G|\le1\) 写 \(D F=(1-\tau_a)F\)。用
\(1-P=n^{-1}\sum_i Q_i\) 望远镜，
\[
 \begin{split}
    |\langle D F,G\rangle|
       &\le |\langle D F,P^k G\rangle|
       +\ell(D F)^{\mathsf T}(1-c{\cal A})^{-1}\ell(G)\\
       &\quad +(2C_c/\theta)\|\ell(D F)\|_1 (k/n)\sqrt\epsilon .
 \end{split}                                                       \tag{J12}
\]
当固定 \(R\) 上 \(\epsilon\to0\)，选 \(k\to\infty,\ k\sqrt\epsilon\to0\)，(J11) 给 \(h=P^kG\) 满足 (J1) 的前提。第一项由 (J1) 趋零，第三项也趋零。该证明没有要求固定 \(R\) 的均值零空间上全部模式有隙。若用放宽的 (J8)，取 \(k=\lceil B n\log(2+R)\rceil\) 并按 [CLOCK](CLOCK.md) 的步骤处理第一项。

置 \(r=e^{-\operatorname{arcosh}(1/(2c))}\)，直接代入递推得
\[
       [(1-c{\cal A})^{-1}]_{ij}
        =\frac1{\sqrt{1-4c^2}}\sum_{z\in\mathbb Z}r^{|i-j+zn|}.
                                                                    \tag{J13}
\]
在两个固定片数的窗口上，(J12) 的第二项由常数倍的 \(r^d\) 控制，\(d\) 为两个支架的最短圆距离。

## 4　真实物理读数与锐度

给 \(F\) 取 \((0,a)\) 内离两端有正余量的有界小盒读数，先按给定 \(X_0,X_1\) 取真条件均值。此后它是两片的模至多一函数。任何互离带之间的配对，在各自按两端片取条件均值后精确不变，因各段内部条件独立。取 \(G\) 为相隔 \(s\) 步的反射读数的同样投影。平移或反射不改变这个构造。于是 (J12)–(J13) 对反射配对 \(q_s\) 给
\[
               |q_s-q_{s+1}|\le C_c r^s
\]
在先细化再扩盒、固定 \(s\ge3\) 时成立。两个支架和单步差的固定宽度计入常数。若用 [CLOCK](CLOCK.md)，在首尾两个整数格步位置可将两片投影换回原带读数。中间移动观测时使用离两端都有余量的原带。

按 [COLLISION §1](COLLISION.md)，任何一个支撑相的非空正能窗都有一个真实原格有界代理，其整数时刻反射矩来自混合中的非负谱，且在该窗内有正质量。可以选足够小的开盒放在 \((0,a)\)。若 \(a\ne1\)，一种做法是只取整数 \(a\) 且 \(R\) 沿整除列，则测度按 \(z\mapsto z^a\) 推送。更一般的固定格对齐 \(a\) 下，直接将 [uv53 §3](../../2026-12-12/uv53/README.md) 的小盒代理用到物理 \(a\) 的格步平移。原词在固定有限个时距的分离误差一致小，可以先取空窗中的连续滤波再以多项式逼近，将正质量保给一份固定层代理。其余反射矩沿同一见证再取聚点，按 [ONE §2](ONE.md) 的两端权得到 \([0,1]\) 正谱。故若有正能 \(E<-a^{-1}\log r\)，某闭内窗上 \(z=e^{-aE}>r\)，矛盾。得到 (J7)。

二分之一的尺度是锐的。取方差一、相邻相关 \(0<\rho<1\) 的定常实高斯 Markov 链，条件于三步端点的中间二变量精度矩阵与
\(\left(\begin{smallmatrix}1+\rho^2&-\rho\\-\rho&1+\rho^2\end{smallmatrix}\right)\)
成正比。普通相关和最大相关均为 \(c=\rho/(1+\rho^2)\)。后者可将归一化变量的 Hermite 指数母函数相乘取期望，得到第 \(j\) 阶正交归一多项式间的系数为 \(c^j\)，非同阶为零。稠密性由高斯指数矩和 Fourier 唯一性。于是
\(\operatorname{arcosh}(1/(2c))=-\log\rho\)，正是其一步指数。这个例子仅校验常数。

也有一个有限 Wilson 权上完全取等的常数校验。取 \(1^3\) 空间格的 \(\mathbb Z_2\) 圆，三根空间自圈分别给独立 Ising 链，每条链的未归一一步核为
\(\left(\begin{smallmatrix}1&q\\q&1\end{smallmatrix}\right)\)，\(q=e^{-2\beta}\)。设 \(\rho=(1-q)/(1+q)\)。对两端的任意二值选择，中间两片的二乘二表行列式绝对值除以四个行列边缘乘积的平方根，均为
\[
              c=\frac{1-q^2}{2(1+q^2)}
                    =\frac{\rho}{1+\rho^2}.
\]
这是中心化最大相关，因为每侧中心化空间只有一维。多条链的归一矩阵按张量积组合，第二奇异值仍为 \(c\)。在任意长圆上核的首两值之比为 \(\rho\)，正好得到上述常数。[checks_bridge.py](checks_bridge.py) 对 16 张表用有理数复核。该有限群模型只用于确认阈值锋利。
