# 原空间表的中心化子坐标

沿 [GENERAL (1350)–(1357)](GENERAL.md)。取三空间周期 \(4\le L_j\le L=h^{-o(1)}\)，点数 \(V=\prod L_j\)，正边数 \(E=3V\)，指定轴 \(i\)，轴长 \(m=L_i\)，平行线数 \(M=V/m\)。各表用乘积测地距或按固定忠实表示的归一实迹弦二范数。\(R(X)^2=\sum_f|P_f(X)-I|^2\) 为磁面总弦平方，未除体积。置
\[
 h=\beta^{-1/2},\qquad \delta=h^{99/100},\qquad
 \eta=h^{2/5},\qquad h_0=h^{1/15},\qquad
 \theta=c_0 h_0,\quad\mu=c_1\theta/m .
                                                                    \tag{1358}
\]
\(c_0>0\) 预先固定，\(c_1>0\) 足够小。\(P(L)\) 允许为逐式不同的固定多项式。全程仅假设
\[
      R(X)\le C\delta,\qquad
      g_i(X)\in\mathscr N(J;2\theta,C\eta)
                     \quad\text{在一个指定根的轴绕圈上}.
                                                                    \tag{1359}
\]
取 \(2\theta\) 只为后续放宽。均值角离两端至少 \(h_0/5\) 的情形，可取 \(c_0=1/12\)。这里 \(J\) 对应原群非平凡中心步。另两轴不设角径限制。

## 1　每站轨道与缺陷

以 \(U_x(X)\) 记从站 \(x\) 出发的正向轴绕圈。同轴平行绕圈经连接两起点的坐标路共轭后，距离至多 \(C L^2 R(X)\)。这是将整圈逐次换过坐标路，每次交换两个步长只用一个面。故各站绕圈均在
\(\mathscr N(J;2\theta,C'\eta)\)
中，承接 (1353) 的参数。记
\(l_x^0=\Xi(U_x(X))\in\mathcal L=G/H\)。
在 \(\mathcal L\) 中取基点 \(J\)。对一根边 \(e=xy\)，有
\[
  \operatorname{dist}_{\mathcal L}(l_x^0,X_e\cdot l_y^0)
      \le \frac C\theta
           \operatorname{dist}_G(U_x(X),X_e U_y(X)X_e^{-1}) ,
\]
因 (1356) 及共轭等变性。右端两圈之差沿该边平移轴向一周逐面支付，每个面在全边求和中至多重复 \(m\) 次。轴向边上差为零。用每个和的 Cauchy 得到
\[
 \begin{split}
 {\cal E}_X(l)&=\tfrac12\sum_{e=xy}
                         \operatorname{dist}_{\mathcal L}(l_x,X_e\cdot l_y)^2,\\
  \sqrt{2{\cal E}_X(l^0)}&\le C R(X)/\mu,\qquad
  \operatorname{dist}(l^0(X),l^0(Y))\le C\operatorname{dist}(X,Y)/\mu .
 \end{split}                                                       \tag{1360}
\]
最后一式对同域两端成立。逐条圈比较各自的边积，每边在所有起点中也至多用 \(m\) 次。

## 2　选取同一支的真正正交横截

取 \(l\) 在 \(l^0\) 的 \(b_*\mu^2\) 球内，\(b_*>0\) 为固定小数。逐站选 \(k_x\cdot J=l_x\)。短商测地给出唯一
\[
  k_x^{-1}X_e k_y=\exp(p_e)A_e,\quad
    p_e\in\mathfrak m,\quad A_e\in H,\qquad
   (D_A v)_e=v_x-\operatorname{Ad}_{A_e}v_y,\quad v\in\mathfrak m^V .
                                                                    \tag{1361}
\]
确实商测地由双不变群上的水平测地投影得到，故
\(\|p\|^2=2{\cal E}_X(l)\le C(\delta/\mu+b_*\mu^2)^2\)。
在 \(l=l^0\) 时，所选站点标架使 \(k_x^{-1} U_x(X) k_x=C_{t_x}e^{B_x}\)，
\(|B_x|\le C'\eta,\ d(t_x)\ge 3\theta/2\)。丢去 \(p\) 只改变绕圈
\(O(m\delta/\mu)=o(\theta)\)，由 (1354)，
\(I-\operatorname{Ad}_{U_x(A)}\) 在 \(\mathfrak m\) 上最小奇异值至少 \(c\theta\)。在上面整个球内，沿各站短测地移动标架，\(A\) 的改变量至多 \(C b_*\mu^2\)，绕圈至多 \(C m b_*\mu^2=o(\theta)\)。残余 \(H\) 标架只作等距，所以得到
\[
                \|D_A v\|\ge\mu\|v\|.
                                                                    \tag{1362}
\]
这是沿轴求和 \(D_Av\) 得 \((I-\operatorname{Ad}_{U_x(A)})v_x\)，再用 (1360) 的次数计数。

沿 \(k_x\mapsto k_x e^{t v_x}\) 的测地取一次、二次变分，
\[
   \partial_v{\cal E}_X=-\langle p,D_Av\rangle,\qquad
   \partial_v^2{\cal E}_X=\|D_Av\|^2+O(\|p\|\|v\|^2).
\]
同 [第 78 轮 LINE (1306)](../small-shape78/LINE.md)，第一式用 \(\operatorname{Ad}_{e^{p_e}}p_e=p_e\) 对端点速度配对，第二式在 \(p=0\) 是商对数的微分平方，余量由每根边的固定维局部图给出。这里仅用商度量和 \(H\) 对 \(\mathfrak m\) 的保持性。由 \(\delta=o(\mu^5)\)，可取 \(b_*\) 使球内 Hessian 至少是 \(\mu^2 I/2\)。边界上二次下端 \(c b_*^2\mu^6\) 压过一次项 \(C b_*\delta\mu\)，故有唯一内点极小 \(l(X)\)，且光滑、等变。强凸性和 (1360) 给
\[
 \boxed{\quad
    \operatorname{dist}(l(X),l^0)\le C R(X)/\mu^2,\qquad
       X^k=e^pA,\quad\|p\|\le C R(X)/\mu,\quad D_A^*p=0 .
 \quad}                                                            \tag{1363}
\]
这是在指定的一支内最近化，其他中心或共轭支未被加进积分。

在此极小点，标架从 \(l^0\) 移动的代价只有 \(C R(X)/\mu^2\)。所以
\[
 \begin{split}
    U_x(A)&=C_{t_{A,x}}\exp B_{A,x},\quad
       B_{A,x}\in\mathfrak k,\quad |B_{A,x}|\le C''\eta,\\
    |t_{A,x}-t_x|&\le P(L)\delta/\theta^2,\qquad
       d(t_{A,x})\ge\theta,\qquad R(A)\le C R(X).
 \end{split}                                                       \tag{1364}
\]
第一行的等式在真实 \(H\) 里成立，不需再将 \(J\) 变向。确实 \(U_x(A)\in H\)，相较原始基点标架中的 \(C_{t_x}e^{B_x}\) 改变
\(O(R(X)/\mu^2+m R(X)/\mu)\)。在 \(H\) 的单位附近取小对数按 (1351) 分解即可。各站的 \(t_x\) 还满足 \(|t_x-t_{x'}|\le P(L)\delta\)，由 (1356) 后的局部等距估计和共轭不变性。磁弦界用 (1351) 的 \(C_\pi\) 共轭分偶、奇部。偶部为 \(P_f(A)-I\) 加 \(O(\sum_{e\in f}|p_e|^2)\)，故 \(R(A)\le R(X)+C\|p\|^2\)，再用 (1363)。

## 3　横向若另有限制

对另一轴同一基点绕圈 \(g_j\)，(1359) 给
\[
 \operatorname{dist}(g_j,\ Z_G(\Xi(g_i)))
    \le C\operatorname{dist}_{\mathcal L}
                  (\operatorname{Ad}_{g_j}\Xi(g_i),\Xi(g_i))
    \le P(L)\delta/\theta .
\]
第一步因稳定子正是对应 \(H\)，第二步在交换整圈后的 \(g_i\) 上用 (1356)。若还需读取横向半单角，可用
\(D_j=\|P_{\mathfrak k_x}(I-\operatorname{Ad}_{g_j})P_{\mathfrak k_x}\|_{\rm op}\)，
其中 \(\mathfrak k_x=[\ker\operatorname{ad}\Xi(g_i),\ker\operatorname{ad}\Xi(g_i)]\)。
在极小点标架及 \(A\) 上改变量至多 \(P(L)\delta/\theta^2\)，与 (1364) 相同。\(D_j\) 对 \(H\) 元在单位附近量度其到 \(Z(H)\) 的距离，因为 \(\operatorname{Ad}(H)\) 在 \(\mathfrak k\) 上的核正是 \(Z(H)\)。这里用 \(H\) 连通且固定 \(J\)。后面的 [真空比较](VACUUM.md) 会直接对全部 \(H\) 表取上端，因此不需要使用任何 \(D_j\) 限制。
