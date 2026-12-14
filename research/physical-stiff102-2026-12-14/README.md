# 第 102 轮　从两张空间片恢复颜色运输，及检验正隙的一对热圆

2026 年 12 月 14 日。**四维正质量间隙仍未证明。**
在原 Wilson 圆上，得到一个关于隐藏时间键的空间读取门槛，
以及含全部中心扇区的普通热迹的条件判据。前者是裸格上的短距离结论。
后者仍缺实际低温上界。两部分共用真实转移和规变约定，没有以第一部分给第二部分代付。

## 1　能由两片恢复到什么程度

固定紧连通半单群与忠实酉表示，四维各向同性普通 Wilson 格。
给相邻两张原空间片 \(X,Y\)，\(q_x\) 为从 \(X\) 到 \(Y\) 的真时间键。
目标是原点处的条件均值 \(B=E[\operatorname{Ad}(q_0)\mid X,Y]\)。
误差取原圆及算法随机数下的均方根。四周期格步数至少 \(\beta\)，
令 \(\beta\to\infty\)，也允许逐盒先取时间真空。
在原点两片各读半径 \(r\) 的整立方，存在误差 \(o(\beta^{-1/2})\)
的估计器当且仅当
\[
                    r/\beta^{1/3}\longrightarrow\infty .
\]
给更大的读取半径时实际只需一段任意慢增长的倍数，物理长度仍趋零。
误差目标是恢复最优预测值，真实时间键自身还有条件涨落。

* **下端**。[预定任意边 (37)](math_tools/handoffs/2026-12-14/physical-stiff102/NECESSARY.md) 在原四维场上作保持已读边的规变，
  连插值速度的导数一起收费。[自适应版 (R1)](math_tools/handoffs/2026-12-14/physical-readtest102/README.md)
  给定全 \(Y\)，按既往记录读 \(X\)，令 \(N\) 为读到的根连通分量不断删去非根叶边后
  剩余的边数，则
  \(\|F-B\|_2\ge c_G E(1+N)^{-1/2}-o(\beta^{-1/2})\)。
  因而每片 \(N/\beta\to\infty\) 依概率是必要条件。允许交错读和随机停止，
  不允许预先编码未被查询的场。只有一个独立回路时仍有连续稳定子。
* **上端**。[两次平滑和一次修正 (29)](math_tools/handoffs/2026-12-14/physical-stiff102/ONCE.md)
  用[磁面差分 (24)](math_tools/handoffs/2026-12-14/physical-stiff102/OBSERVE.md)、小步散度和粗场的四矩。
  读取半径 \(O(\beta^{1/3}\log^2\beta)\)。
  [独立审计](math_tools/handoffs/2026-12-14/physical-onceaudit102/README.md) 把此版的十六次差分改成一次。
  [停止平均 (46)](math_tools/handoffs/2026-12-14/physical-stiff102/COMPACT.md) 用原十六次差分，
  保留首次出盒的贡献，允许把对数平方换成任意慢发散因子。
  [双频带算法](math_tools/handoffs/2026-12-14/physical-orient102/README.md) 给另一解，消掉时间圆回绕项，
  允许时间周期任意慢趋无穷及空间最短周期远大于 \(\beta^{1/3}\)。
  步数为实数运算计数，常数尚未优化。
* **噪声**。[原层 (1)–(6)](math_tools/handoffs/2026-12-14/physical-stiff102/WORK.md) 与[高斯耦合 (7)](math_tools/handoffs/2026-12-14/physical-stiff102/COUPLE.md)
  给整表同一份边高斯。[联合律 (11)](math_tools/handoffs/2026-12-14/physical-stiff102/LAW.md) 在中心商上把两次重抽的
  相对对数除以 \(\beta^{-1/2}\)，给出与协变格林卷积的逐点均方耦合，
  固定点数的极限为三维无质量格林核的两倍。
  [整层条件熵 (17)](math_tools/handoffs/2026-12-14/physical-stiff102/ENTROPY.md) 与[试高斯 (23)](math_tools/handoffs/2026-12-14/physical-stiff102/GAUSSIAN.md)
  还给出每点 KL 误差趋零。它不保证整张片的总变差趋零。

基本 \(SU(2)\) 取四元数，独立条件重抽 \(q,q'\)，
\(s_x=\operatorname{Re}(q'_xq_x^{-1})\)。在有界长宽比下，
\[
   \sup_{x,y} E\left|\beta(1-E_*s_xs_y)-6g_3\right|\to0,\qquad
   g_3=0.252731009859\ldots .
\]
[相对场卷](math_tools/handoffs/2026-12-14/physical-relative102/README.md) 给出更宽限序。
这是两副本的相对中心有序。Grady 的[早期双副本模拟](https://arxiv.org/pdf/0907.4102#page=5)
使用相应空间和。这里没有判断临界耦合、规范不变场的时间谱隙或实测混合性。
在 \(U(1)^3\) 上同样能构造三个局部颜色数，真实伴随运输恒等，
\(B\) 直接可知，(37) 中 \(J=0\)。不能将此处反演用于该群。

## 2　与物理转移的分界

[裸静荷](math_tools/handoffs/2026-12-14/physical-relative102/STATIC.md) 在固定格步距 \(z\) 给基本 \(SU(2)\)
\(\beta V_\beta(z)\to3[g_3-g(z)]\)，相邻点给 \(1/2\)。
[未投影转移](math_tools/handoffs/2026-12-14/physical-relative102/GAUSS.md) 的最低非零局部规范荷也给 \(1/2\)。
[增长格距与四边首项](math_tools/handoffs/2026-12-14/physical-lawtest102/README.md)
对固定不可约表示、\(R=o(\beta)\)、\(R=o(L_{\min}^2)\) 及其余几何条件，
给真静荷首项及长宽同阶直矩形
\(-\beta\log W=(C_\tau g_3+o(1))(R+\ell)\)。
这些量含裸自能。普通 Gauss 热迹的低能物理态并不携带这种局部规范荷。

## 3　真实热表只需一种长方体

采用[原热表与支撑相回传](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)
全部纸面条件，涉及十月构造和第 83–101 轮列出的依赖。
取 \(u_n=2^n u_0\)，同一空间 \(u_n(4,8,32)\)。
时间 \(u_n\) 与 \(32u_n\) 的普通圆各取一对完整对径片。
记 \(J_n\) 为两律亲和度取负对数，
\(S_n(t)=\log\mathscr Z_0(tu_n;u_n(4,8,32))\) 为同空间普通首根归一对数迹。
逐点开根再乘核给
\[
             J_n=\frac{S_n(1)+S_n(32)}2-S_n(33/2).
\]
各固定有限前缀先于原两层极限，不要求对形状有统一加细速度。
在这些条件下，下面任一项足以推出指定支撑相有共同正质量隙。

1. [单空间判别及压强证书](math_tools/handoffs/2026-12-14/physical-affine102/README.md) 与
   [前缀判据 §8](math_tools/handoffs/2026-12-14/physical-thermtest102/README.md) 给
   \(\sum_{N\ge1} e^{-G_N}/(\log(eN))^{99/100}=\infty\)，
   \(G_N=(256/45)\sum_{n<N}J_n\)。例如 \(G_N\le\log N+O(1)\) 足够。
   逐个 \(J_n\le c/(n+1)\) 时，另有 \(c<1/5.33725011\) 的版本。
2. [能窗计数 §5](math_tools/handoffs/2026-12-14/physical-coldpose102/README.md) 的 \(J_n\to0\)
   加任意稀疏子列上的短圆双副本换序亲和度有固定正下界。
   后者还可由[第 101 轮](math_tools/handoffs/2026-12-14/physical-reference101/README.md)
   固定一个允许倍率的参考积分提供。单独 \(J_n\to0\) 是否足够仍未知。

[倾斜卷](math_tools/handoffs/2026-12-14/physical-tilt102/README.md) 用真实局部面价构造强端低秩，
[对比积分 (22)](math_tools/handoffs/2026-12-14/physical-tilt102/AFFINE.md) 给同一 \(J_n\)
的另一读法。中段响应、中心背景及增长尺度的实际上端仍需证明。
有限格极大裸参数上端中，空间体积按**格点**计，不能改作物理体积。

## 4　复算和已见的限制

下载包根运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

需要 Python、NumPy、SciPy。只验主卷可运行本目录 [check.py](math_tools/handoffs/2026-12-14/physical-stiff102/check.py)。
[旧场检验](math_tools/handoffs/2026-12-14/physical-stiff102/REPLAY.md) 对 16 份原场重算 96 个缝，\(\beta=2.299188\) 时
配对得分差 \(-.00355615\pm.00058217\) 为一整链标准误。
一次校正在这个小格上降低了得分。没有独立生产验收，
没有把局部误差折算成整片转移的总误差。
[来源和审计](math_tools/handoffs/2026-12-14/physical-stiff102/SOURCES.md) 列出适用条件与复核范围。没有整体形式化证明。
