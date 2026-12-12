# 连续中心与实特征标耦合时的原格检验

本页加强 [ABELIAN (119)–(126)](ABELIAN.md)。令 \(H\) 是 \(U(q)\) 的固定紧子群，满足 \(\operatorname{Tr}A\in\mathbb R\) 对所有 \(A\in H\) 成立。取
\[
       G=U(1)H=\{zA:|z|=1,\ A\in H\}\subset U(q),
       \qquad s(U)=1-\Re\operatorname{Tr}U/q .
\]
用 \(G\) 的这个忠实表示，普通四维 Wilson 作用，概率 Haar，全部扇区。例子包括 \(H=\{1\}\) 时的 \(U(1)\)，以及 \(H=SU(2)\) 时的 **\(U(2)\) 定义表示**。后者的角度与 \(SU(2)\) 部分在每个面上相乘，配分一般不分解。保留 \(a=R/L,\ n=L,L-1\) 和 \(F(n)\) 的格步约定。若
\[
                    \liminf_{L\to\infty}\frac{\beta}{\log L}>4 ,
                                                                    \tag{151}
\]
则存在固定 \(\gamma>0\)，使充分大时
\[
 \boxed{\qquad
       a^{-2}F''(L)\ge \gamma^4/R^2,\qquad
       a^{-2}[F(L-2)+F(L)-2F(L-1)]\ge \gamma^4/(2R^2).
 \qquad}                                                          \tag{152}
\]
常数可依赖 (151) 的严格余量。不要求 \(\beta=O(\log L)\)。证明完全在真实有限格进行。中心的连续方向用于选单片读数，给定的半单群没有这种方向。

## 1　一次删面和相邻两个三维胞

写 \(N=nL^3,\ g=\dim G\)。每根边独立取 \(z_e\in U(1)\)、\(A_e\in H\) 的 Haar，再置 \(U_e=z_e A_e\)。由紧群满同态，像正是原 Haar，无须双覆盖的额外因子。对每个正向面 \(p\)，记
\[
     a_p=\operatorname{Tr}A_p/q,\qquad
     \lambda_p=|a_p|,\qquad
     \eta_p=\arg\operatorname{Tr}U_p=\arg(z_p\operatorname{sgn}a_p),
        \qquad  s_p=1-\lambda_p\cos\eta_p .
\]
在迹为零处令 \(\eta_p=0\)，小能量事件中不出现这种点。将 \(\eta\) 按方向反号延到二上链。

沿任一坐标轴，令 \(\mathcal P\) 是同一个格步内任意一批电面。令
\(z_\beta=\int_G e^{-\beta s(U)}dU\ge c_G\beta^{-g/2}\)
对 \(\beta\ge1\) 成立，由单位元半径 \(c/\sqrt\beta\) 的球即得。则
\[
              E\exp\!\left(\beta\sum_{p\in\mathcal P}s_p\right)
                       \le z_\beta^{-|\mathcal P|}.                \tag{153}
\]
确实单边电卷积中 \(w_\beta-z_\beta\) 半正定，因 \(w_\beta\) 是非负特征标组合。将选定的电卷积逐边用 \(z_\beta\) 倍常核作算子下端，张量积、规范投影和同一磁半权均保持此序。与其余步的正转移幂取迹，给出原配分不低于删面配分乘 \(z_\beta^{|\mathcal P|}\)。其他步和所选步的核无需彼此对易。这一证明也适用于奇数轴长。

取固定 \(0<\sigma<1\) 使 \(\sigma\liminf\beta/\log L>4\)，置
\[
             c=1-\sigma,\qquad \delta=\arccos c<\pi/2,\qquad \mu=c^2 .
\]
由 (153) 单面版，全部 \(s_p<\sigma\) 的概率趋一。在此事件上有 \(\lambda_p>c,\ |\eta_p|<\delta\)。因为允许 \(\delta>\pi/3\)，还要证明实角闭合。记 \(D\) 为实上边缘。每个基本三维胞 \(C\) 有 \((D\eta)_C\in\pi\mathbb Z\)。若非零，则
\[
    \sum_{p\subset C}(\alpha_p+|\eta_p|)\ge 2\pi,\qquad
                   \alpha_p=\arccos\lambda_p .
\]
偶数倍非零时只看 \(\eta\) 即够。奇数倍时六个 \(a_p\) 的符号乘积为负。把该胞的六个 \(H\) 面群元按定向搬到同一点并按边界相消的次序相乘得一。例如以三根互异正向步为路径，将正序改成逆序，可按两种次序各作三次相邻交换，所得六个搬运面正好占满胞的六面。给每个面乘其迹符号，乘积变成 \(-I\)。在实归一 Hilbert–Schmidt 单位球面上，酉矩阵的夹角为双不变距离，从 \(I\) 到各改号面是 \(\alpha_p\)，到 \(-I\) 是 \(\pi\)，故 \(\sum\alpha_p\ge\pi\)。再加角度和即得。

对 \(t_p=\alpha_p+|\eta_p|\in[0,\pi]\)，
\(s_p\ge\sin^2(t_p/2)\)。函数 \(\sin^2(t/2)\) 在此区间位于它在 \(\pi/4\) 的切线上方。前半段用凸性，后半段用凹性及切线在 \(\pi\) 处小于一。因此非闭胞的总作用有下端
\[
       S_C=\sum_{p\subset C}s_p
         \ \ge\ d_0:=6\left(\frac{2-\sqrt2}4+
                                \frac{\sqrt2\,\pi}{48}\right)>1 .  \tag{154}
\]

若有一个非闭胞，则含它的任一基本四维胞的边界上必有另一个非闭胞，由 \(D^2\eta=0\)。对四维胞的两个不同边界三维胞 \(C,C'\)，取它们共有的两根方向轴 \(i,j\)。若平行，任选其中两根。两胞每张面均含其中至少一根轴，若有共用面，它同时含这两根轴。在两胞面并集中记含 \(i\) 的面为 \(\mathcal P_i\)，含 \(j\) 的为 \(\mathcal P_j\)。每组至多八张，沿自己的轴在**同一个电层**内。记 \(S_{\mathcal P}=\sum_{p\in\mathcal P}s_p\)，则
\[
 S_C+S_{C'}\le S_{\mathcal P_i}+S_{\mathcal P_j},\qquad
           P(S_C\ge d_0,\ S_{C'}\ge d_0)
                    \le e^{-\beta d_0} z_\beta^{-8}.
\]
末式用 Cauchy 及 (153)。共有至多 \(28N\) 个这样的胞对。由 (151)，以概率趋一有
\[
                 \lambda_p>c,\quad |\eta_p|<\delta
                  \quad(\text{所有 }p),\qquad D\eta=0 .            \tag{155}
\]
本节只用全小能量事件推 (155)。在下文给定 \(H\) 边后，保留 (155) 本身，避免再加一份依赖 \(\lambda_p\) 的逐面角度截止。

## 2　给定其余群元后的谐通量

记 \(b_p=1-\lambda_p\ge0\)。由 \(b_p\le s_p\) 及 (153)，以概率趋一
\[
             \frac1{6N}\sum_p e^{\beta b_p}\le\beta^{g/2+1},
       \qquad \frac1N\sum_p b_p^2
              \le C_G\frac{\log^2(2+\beta)}{\beta^2}.               \tag{156}
\]
第一式用 Markov。第二式在 \(b_p\le (g/2+5)\log(2+\beta)/\beta\) 与其余位置分别求和即得。该条件只读 \(H\) 边。现在在 (155) 和 (156) 的交集上条件化，固定一组有非空角度分支的 \(H\) 边。

与 [ABELIAN (121)](ABELIAN.md) 相同，在闭角支上写
\[
   \eta=h+x,\qquad x\in\mathcal E=\operatorname{im}(D:C^1\to C^2),
        \qquad h_{\mu\nu}=\frac{\pi k_{\mu\nu}}{L_\mu L_\nu},
                          \quad k\in\mathbb Z^6 .                 \tag{157}
\]
整张坐标面的角和是 \(\pi\) 的整数倍，奇偶由该面上 \(a_p\) 的符号确定。各方向的 \(k_{\mu\nu}\) 可独立改变偶数。确实只在该方向加常值 \(2\pi/(L_\mu L_\nu)\) 的二上链，减去 \(2\pi\) 乘同向面中起点满足 \(x_\mu=x_\nu=0\) 的指标，即为闭且零平均的实上链，按 Fourier 重建属于 \(\mathcal E\)。指数化时所减部分为一。故在给定符号的陪集里必有一支 \(h_0\) 满足所有 \(|k_{\mu\nu}|\le1\)。当格数大时该常值本身在开角域内。因 Haar 在所用陪集上均匀，各有效分支的原角体积密度相同。

取 [ABELIAN 第 2 节](ABELIAN.md) 中在 \([-\delta,\delta]\) 等于 \(1-\cos\) 的凸扩张 \(v\)。公共因子 \(\exp(-\beta\sum b_p)\) 可先消去。写 \(X=\sqrt\beta x,\ H_0=\sqrt\beta h\)，在完整 \(\mathcal E\) 上取密度正比于
\[
   e^{-W(X+H_0)},\qquad
       W(Y)=\beta\sum_p\lambda_p v(Y_p/\sqrt\beta),\qquad
                   \mu I\preceq\nabla^2 W\preceq I .
\]
记 \(\Phi(h)=\log\int_{\mathcal E}e^{-W(X+\sqrt\beta h)}dX\)。沿 [ABELIAN (122)](ABELIAN.md) 的 Schur 补及偶性，
\[
     -\tfrac12\beta\|h\|^2\le\Phi(h)-\Phi(0)
                          \le-\tfrac12\mu\beta\|h\|^2.             \tag{158}
\]
左端只舍去二次导数中的非负方差。这里 \(\Phi(0)\) 即使不在给定的奇偶支内也可作凸积分的比较点。
又 \(\pi^2|k|^2/2\le\|h\|^2\le2\pi^2|k|^2\)。只要证实每个固定 \(|k|\le K\) 的凸律以概率 \(1-o(1)\) 落在原开角域，就能用 \(h_0\) 给分母下端，取足够大的固定 \(K=K(\mu)\) 后，全部 \(|k|>K\) 的相对总重由 (158) 的高斯尾控制为 \(o(1)\)。以下小量均对 (156) 和固定的 \(|k|\le K\) 一致。

## 3　有谐通量时均值仍小

令 \(E_t\) 使用势 \(W(X+tH_0)\)，\(u_t=E_t X,\ 0\le t\le1\)。\(\Pi\) 为到 \(\mathcal E\) 的正交投影。写 \(Q=\nabla^2 W(X+tH_0)\)。对任一 \(\mathcal E\) 上的单位向量 \(b\)，对 \(t\) 求导再用 Cauchy 和 (122)，有
\[
    |\langle b,\dot u_t\rangle|
     =|\operatorname{Cov}_t(\langle b,X\rangle,
                          H_0\cdot\nabla W(X+tH_0))|
       \le \mu^{-1}(E_t\|\Pi QH_0\|^2)^{1/2}.
\]
关键是 \(v''(t h_p)H_{0,p}\) 在每个方向上空间常值，其投影严格为零。分段导数满足 \(|(v'')'(y)|\le |y|\) 几乎处处，故
\[
      |Q_{pp}-v''(t h_p)|
             \le b_p+ |h_p|\,|X_p|/\sqrt\beta+ X_p^2/(2\beta).
\]
在 \(\|u_t\|\le1\) 的范围，所有坐标的二阶、四阶矩有一致上端，因线性倾斜后 (122) 仍给次高斯中心矩。又 \(\|h\|_\infty\le C_K/\sqrt N,\ \sum h_p^2\le C_K\)。所以
\[
 E_t\|\Pi QH_0\|^2
   \le C_{\mu,K}\left[\frac\beta N\sum_p b_p^2+\frac1N+\frac1\beta\right]
                  =o(1).                                         \tag{159}
\]
因 \(u_0=0\)，由连续性得 \(\sup_t\|u_t\|=o(1)\)。特别这里无 \(\beta/N\) 项，允许 \(\beta\) 远大于盒体积。

在 \(t=1\) 考察单一角 \(Y=h_p+X_p/\sqrt\beta\)。若该坐标在 \(\mathcal E\) 中恒零则无需处理。否则其边缘密度写作 \(e^{-V_p(y)}\) 乘归一常数，\(V_p(y)-\beta\lambda_p v(y)\) 凸。理由与 (158) 相同，在固定该坐标的纤维上应用 (122)，把这一坐标的 Hessian 留在纤维积分外。纤维方向仍有 \(\mu I\) 的下端。故 \(V_p''\ge\beta\mu\)。记极小点 \(y_0\)。分部积分
\(E[(Y-y_0)V_p'(Y)]=1\) 给
\(E|Y-y_0|^2\le1/(\beta\mu)\)。结合 (159)，有
\(|y_0|\le C_K N^{-1/2}+O_\mu(\beta^{-1/2})=o(1)\)。
沿两侧从极小点出发，用凸函数的支撑线得
\[
 V_p(\pm\delta)-V_p(y_0)
 \ge\beta\lambda_p[v(\pm\delta)-v(y_0)-v'(y_0)(\pm\delta-y_0)]
 \ge\beta\lambda_p \sigma-o(\beta).
\]
把 \(y\ge\delta\) 的积分平移 \(\delta-y_0\) 至 \(y_0\) 的右边，由凸割线单调，尾概率至多 \(e^{V_p(y_0)-V_p(\delta)}\)。左尾同理。因此
\[
 P\big(\exists p:\ |h_p+X_p/\sqrt\beta|\ge\delta\big)
 \le 2e^{-\beta\sigma+o(\beta)}\sum_p e^{\beta b_p}=o(1)             \tag{160}
\]
由 (151)、(156) 及 \(\sigma\) 的选择。这就完成了 (158) 后的分母和尾估计。至此对有界读数，可以先在各有界通量的完整凸律中计算，再按真实权重平均，误差趋零。

## 4　平移平均与原片读数

在 \(t=1\) 的完整凸律，(123) 的分部积分与上端证明给
\[
  0\preceq \operatorname{Cov} X-\Pi
     \preceq \mu^{-1}\Pi\operatorname{diag}
       \left(b_p+\tfrac12E(h_p+X_p/\sqrt\beta)^2\right)\Pi .
                                                                    \tag{161}
\]
确实在 \(\mathcal E\) 上，以 \(Q_{\mathcal E}=\Pi Q|_{\mathcal E}\) 写
\(Q_{\mathcal E}^{-1}-I\preceq\mu^{-1}(I-Q_{\mathcal E})\)。下端只用 \(Q\preceq I\)，无需均值为零。

取 [ABELIAN 第 3 节](ABELIAN.md) 的空间波向量，为与 \(b_p\) 区分记作 \(l_j\)，即
\[
         l_j\cdot X=\frac{\sqrt2}L\sum_z
                         \cos(2\pi z_1/L)X_{12}(j,z).
\]
常值 \(h\) 不贡献。由 (124) 有 \(\|\Pi l_j\|^2\le20\)，且对每张面
\[
                 \frac1n\sum_{j=0}^{n-1}|(\Pi l_j)_p|^2
                     \le\frac{2}{N}\|\Pi l_0\|^2.                 \tag{162}
\]
因为投影平移等变，在固定时间、固定方向的空间片内，仅有一对正负空间频率，点值平方至多为空间平均的两倍。对 \(j\) 求和即得。由 (156)、(159)、(161)–(162)，
\[
    \frac1n\sum_j E[(l_j\cdot X)(l_{j+k}\cdot X)]
                  =\langle\Pi l_0,\Pi l_k\rangle+o(1)
\]
对每个时距 \(k\) 一致。交叉余项由 (161) 的非负性和 Cauchy 控制，平均对角余项至多
\(C_{\mu,K}[(N^{-1}\sum b_p^2)^{1/2}+N^{-1}+\beta^{-1}]\)，均值项由 (159)。不要求在给定 \(H\) 边后还有平移不变性。

在原模型中用单片
\[
 U_j=M^{-1}\operatorname{clip}
       \left(\frac{\sqrt{2\beta}}L\sum_z
          \cos(2\pi z_1/L)\arg\operatorname{Tr}U_{12}(j,z),-M,M\right).
\]
完整凸律下每个剪裁前的实变量有均值 \(o(1)\) 和方差代理 \(20/\mu\) 的中心次高斯界。设 \(s^2=80/\mu\)。当 \(M\ge2\) 时，充分大格上剪裁差的平方均值至多 \(4s^2e^{-M^2/(2s^2)}\)，未剪裁二阶矩至多 \(s^2\)。选固定 \(M\) 使 \(8s^2e^{-M^2/(4s^2)}<\Delta/4\)，\(\Delta\) 如 (124) 的两个极限之差。按 (160) 回到角域、(158) 排除大通量，再去掉 (155)、(156) 的条件，均只对有界读数使用。最后由原 Wilson 律的时间平移不变，时间平均即等于起点零的期望。故 (125) 成立，取
\(\gamma=\Delta/(2M^2)\)。直接应用 (126) 及其后的两步，分别在 \(L\) 与 \(L-1\) 热圆上得到 (152)。

这一检验使用非阿贝尔反射正作用的全部真实边，圆方向在这里通过单片的 \(\arg\operatorname{Tr}U_p\) 读出。结论需要标量圆乘实特征标这一明确结构。它不推出所有有连续中心的任意表示都具有同一性质，也不妨碍在指定半单群上另证指数上端。

