# 只看下端一层也能选到损失不小的穿面

2026-12-29。独立复核 [O1–9](Axes.md)、[O10–15](External.md)、[O16–23](Signs.md) 和 [R1–17](Wilson.md)、[C1–9](Control.md)。[积分与依赖核对](Review.md) 说明 [SKT6](../physical-socket261/README.md) 的真积分、外段及信息的边界。[四点条件](Four.md) 在 O4 中把二十点独立降至四点，两点不相关也给趋零。[有限复算](check_audit.py) 不作 Wilson 抽样。

## 1　单层反查

沿 O1 的四维各向同性基本表示 \(SU(2)\) 普通 Wilson 圆、裸史、重数、归一和限序。每个物理单位有 \(k\) 格步，\(L=\log k,\ \beta\to\infty,\ \beta\le B L\)。在测谱单片上取法向相邻两张横向二维切片，下端和上端的切向键分别记为 \(V,W\)，穿过它们的整层键为 \(a\)。两横向和法向周期都 \(\asymp k\)。测谱圆取原来的固定正物理长。第 1–4 节不需要有界热迹。

**结论。** 有一张确定的、只读 \(c=V\) 的表 \(g(V)\)，给出 SKT6 的非负 Haar 酉操作 \(a\mapsto g(V)a\)。表值逐点规不变，横向平移协变，非中心轴均取同一实验室方向。高概率下同时有
\[
 D=L,\qquad U\asymp L/\beta,\qquad
 \max_e u_e/U\le C e^{A\beta}/k^2,\qquad AB<1/2 .
 \tag{Q1}
\]
其余样本全不动。因而表满足 O2 的全独立实现、C5 的分散要求，抽边却满足
\[
 \boxed{\quad \liminf\mu>0,\qquad I_1\asymp\beta .\quad}             \tag{Q2}
\]
这里 \(u_e=2-2\Re g_i\Re g_j,\ U=\sum u_e\)，抽边按 \(1_{\{D>L/10\}}u_e/U\)，空缺补墓地。原场为真实普通圆，\(\mu\) 是抽到的穿面损失均值。对任何固定 \(C_1\)，[C6](Control.md) 失败的原概率都有正下限。故只把上端从控制中删掉，不能补足 O8 的 \(o(\beta)\) 信息条件或 C6。Q2 不给热窗算子范下界。

## 2　同一位置连续两层都异常的重叠

令 \(f\) 遍历该二维切片的 \(m\asymp k^2\) 张横向正方格，\(v_f(V)=1-\Re P_f(V)\)。固定 \(h>0\)。允许 \(F_f(V),G_f(W)\ge0\) 各自依赖所在层的全部横键，在相应的 \(v_f<h\) 处为零，且逐片
\(\sum_f F_f^2,\sum_f G_f^2\le1\)。若法向共有 \(n\) 格，则
\[
 \boxed{\quad E\sum_f F_f(V)G_f(W)
       \le m^{1/n}2^{3/2}e^{-\beta h/2} .\quad}                     \tag{Q3}
\]
允许每一层的非零位置极其分散，右侧没有短程热迹比。下文的传递作用于全片积 Haar 二范空间，含两端 Gauss 投影，因而乘子本身不必点规不变。

沿法向切整个四维圆，\(R\) 为该轴的一步正传递，保留两端半权和所有法向键积分。\(D_f\) 为相应三维片上的乘子 \(1_{\{v_f\ge h\}}\)，只看测谱坐标固定处的一张小方格。\(D_f R D_f\) 算子正。把 \(n\) 份闭合，
\[
 \frac{\|D_f R D_f\|_n^n}{\operatorname{Tr}R^n}
 =\Pr\{v_f\ge h\ \text{在全部 }n\text{ 层}\}
 \le (2^{3/2}e^{-\beta h/2})^n .
\]
下标 \(n\) 是 Schatten 范数。末步对 \(n\) 个彼此不同、都含同一**横向**轴的面用 [单轴减权 A1](../physical-allspin280/Local.md)。切圆用法向，减权用横向，两次计算的积分底是同一个普通圆。

令 \(B_0=\sum_f F_f D_f R D_f G_f\)，其中 \(F_f,G_f\) 均作乘子。它分解为行算子 \((F_f)_f\)、直和 \(\bigoplus_f D_f R D_f\) 与列算子 \((G_f)_f^{\mathsf T}\) 的乘积。行列均收缩。于是
\[
 E\sum_f F_f(V)G_f(W)
 =\frac{\operatorname{Tr}(B_0 R^{n-1})}{\operatorname{Tr}R^n}
 \le \frac{(\sum_f\|D_f R D_f\|_n^n)^{1/n}}
           {(\operatorname{Tr}R^n)^{1/n}} .
\]
这就给出 Q3。正传递可用任一共同标量归一。证明不需要给定下端后上端是 Haar，也不需要相邻层独立。

## 3　可见损失的阈值与数目

记 \(S_t(V)=\{f:v_f(V)\ge t\}\)，\(N_t(V)=|S_t(V)|\)。取小固定 \(h=h(B)>0\)，有常数 \(A=O(h)\)、\(c_h>0\) 满足 \(AB<1/2\)。置
\[
       N_* = c_h m e^{-A\beta}.
\]
在每一端 \(N_{2h}\ge N_*\) 的概率为 \(1-o(1)\)。

证明时预选 \(c m\) 个互隔至少三步的方格，各留一根私键 \(u\)。给其余四维原场，这些键独立，条件密度为 \(e^{y\cdot u}/Z\)，\(|y|\le6\beta\)。此格 \(v_f=1-l\cdot u\)，\(|l|=1\)。取密度峰 \(u_0\)，\(y=0\) 时任选。半径 \(C\sqrt h\) 的 \(u_0\) 球帽内有一只半径 \(\sqrt h\) 的帽，其全部点距 \(l\) 的球面角至少 \(3\sqrt h\)。若 \(u_0\) 已距 \(l\) 至少 \(4\sqrt h\) 就以它为心，否则从 \(l\) 径向走到 \(4\sqrt h\)。因此小帽上 \(v_f\ge2h\)，密度至少 \(e^{-C'\beta h}\)。独立 Bernoulli 下尾即给结论。选小 \(h\) 后 \(N_*\gg k^{3/2}\)。

取固定大整数 \(J\)，设 \(t_j=h+jh/J,\ 0\le j\le J\)。以下比值的分母为零时整项取零。定义
\[
 B_j(V,W)=
 \frac{|S_{t_j}(V)\setminus S_{t_{j-1}}(W)|}{N_{t_j}(V)}
 \quad (1\le j\le J).
\]
有
\[
          \liminf E\left[\frac1J\sum_{j=1}^J B_j(V,W)\right]
                  \ge 1/4 .                                       \tag{Q4}
\]
确实 Q3 用两只归一指示向量，得
\[
 E\frac{|S_{t_j}(V)\cap S_{t_{j-1}}(W)|}
          {\sqrt{N_{t_j}(V)N_{t_{j-1}}(W)}}
             \le C e^{-\beta h/2} .
\]
在 \(N_{t_j}(W)\le N_{t_j}(V)\) 且
\(N_{t_{j-1}}(W)\le e^{\beta h/2}N_{t_j}(W)\) 上，交集除以 \(N_{t_j}(V)\) 的期望贡献至多 \(C e^{-\beta h/4}\)。第一件事由沿法向的反射对称至少有一半概率。第二件事失败的 \(j\) 比例，在 \(N_{2h}(W)\ge N_*\) 时至多
\[
 \frac{2\log(m/N_*)}{J\beta h}
     \le \frac{2A}{Jh}+o(1),
\]
由相邻比值的对数望远镜得到。先定 \(h\)，再取 \(J>16A/h+1\)。扣除两端计数过少的概率即得 Q4。这里取的是阈值平均，选表无须知道哪一个阈值对实得上端有利。

## 4　同一张确定表与单边信息

在 \(N_{2h}(V)\ge N_*\) 上置
\[
 w_f=\frac1J\sum_{j=1}^J
                 \frac{1_{\{f\in S_{t_j}(V)\}}}{N_{t_j}(V)},\qquad
 \theta_i^2=\frac{L}{4\beta}\sum_{f\ni i} w_f,\qquad
 g_i=\cos\theta_i+\mathbf n\sin\theta_i
\]
其中 \(\mathbf n\) 为固定单位虚四元数。其它样本取 \(g=1\)。总权一，\(\max w_f\le N_*^{-1}\)，\(\max\theta_i=o(1)\)，\(\beta\sum_i\theta_i^2=L\)。每层共同号取正号，且 \(u_e\asymp\theta_i^2+\theta_j^2\)。这就证明 Q1。对任一边 \(e\)，有 \(u_e/U\ge c\sum_{f:\,e\subset\partial f}w_f\)。

把上端小方环沿四根 \(a\) 搬到下端，沿四条边作乘积望远镜。逆向边的弦长不变，因此
\[
   |v_f(V)-v_f(W)|^2\le8\sum_{e\subset\partial f}v(P_e) .
\]
在 Q4 分子上左边至少 \((h/J)^2\)。故
\[
  \mu \ \ge\ c(h/J)^2 E\left[1_{\{N_{2h}(V)\ge N_*\}}
                           \frac1J\sum_{j=1}^J B_j(V,W)\right] .
\]
这给出正下限。因被积损失在 \([0,2]\)，C6 的失败概率也有正下限。

下端点规不改变 \(w_f,\theta_i,g_i\)，故 O2 回拉得到各自独立的均匀球面轴，O3 不改变抽边核。O8 给出 \(I_1\ge \beta\mu/2-\frac32\log2\)。反向用一半质量给墓地、一半均布 \(2m\) 条边的固定参考律，Q1 逐片给相对熵至多 \(A\beta+O_h(1)\)。因此 Q2 成立。甚至对 O11 的任一预定分组，只要 \(\log(1+\sum_j\mathfrak B_j)=o(\beta)\)，其局部费用 \(\chi\) 也为 \(\Theta(\beta)\)，由 O11 与 \(\chi\le I_1\) 即得。

取 \(\pi_V(da,da')=da\,\delta_{g(V)a}(da')\)。两 Haar 边缘都恰为概率 Haar，SKT6 推前就是上述确定表，控制不接触上端。该例显示下端本身已经能提供量级为 \(\beta\) 的抽边信息。原热列压缩、传递谱及质量隙未由反查判定。

## 5　总位移增大时，可允许线性信息密度

Q2 中有正损失。对这类表还有一个与 O4 互补的判据。沿 O2，令 \(\mathbb E_A\) 表示在大 \(D\) 上的原律次概率积分，\(R\) 为抽出的单边。给定原场、全角表与辅助资料后，若每个预定匹配的非中心端点回拉轴联合独立且居中，则对任意 \(0<h<1\)
\[
 \boxed{\quad
 \|\Pi K_>\Pi\|^2
   \le C_h H\left(\mathbb E_A e^{-c_h U}
             +\Pr\{R\ne\dagger,\ v(P_R)>h\}\right) .\quad}          \tag{Q17}
\]
若只有四点独立居中，把指数项改成 \(\mathbb E_A\min(1,1/U)\)。无须角表有外段表示。

用 [Q7 前的两种系数](Four.md)，两头各用所有边的无权判决。单边有害方向实量 \(Y_e\) 满足
\[
 E_N Y_e=-u_e(1-v(P_e))/2,\qquad |Y_e|\le\sqrt{2u_e}.
\]
写 \(\nu=\sum u_e v(P_e)/U\)。在 \(\nu\le(1+h)/2\) 上，总均值至多 \(-(1-h)U/4\)。七色中至少一色的居中和须偏离至少 \((1-h)U/28\) 才可能误判。逐色用独立有界变量的指数界给 \(C e^{-c_h U}\)，四点独立下逐色方差至多 \(2U\)，用切比雪夫即可。若 \(\nu>(1+h)/2\)，则按 \(u_e/U\) 抽出的边有至少 \((1-h)/4\) 的概率见到 \(v>h\)，因为 \(v\le2\)。积分并按 O4 作两端 Cauchy 即证。

对任一固定边参考次概率 \((\pi_e)\)，令 \(\delta_\alpha\) 为抽边真律在非墓地处 \(\log(\alpha_R(q)/\pi_R)>\alpha\beta\) 的质量，分母为零而分子正时算在内。对 \(0<t<1\)，有
\[
 \Pr\{R\ne\dagger,\ v(P_R)>h\}
          \le \delta_\alpha+(1-t)^{-3/2}e^{-(th-\alpha)\beta}.     \tag{Q18}
\]
由 [A1 的卷积单调性](../physical-allspin280/Local.md) 将一面的 \(\beta\) 换成 \((1-t)\beta\)，给 \(E e^{t\beta v}\le(1-t)^{-3/2}\)。在未超阈处用 \(e^{\alpha\beta}\pi_e\) 控制再求和即可。故 \(\alpha\) 可取任一固定小于一的正数，随后选 \(t,h\) 使 \(th>\alpha\)。外段版按 O11 改用 \(\gamma_e\) 作分母和 O10 积分，末项相应换成 \((1-t)^{-3/4}\sum_j\mathfrak B_j\, e^{-(th/2-\alpha)\beta}\)。这两种上端使用信息密度的正尾，单有均值 \(I_1=O(\beta)\) 不保证该尾趋零。

当 \(\beta=o(L)\)，大 \(D\) 部分自动有 \(U\to\infty\)。确实
\(|r_i-r_j|\le1-r_i r_j=u_e/2\)，\(\sum b_i^2\le U/4\)。按 [二维中位数角界](Scale.md)，\(D\le C\beta(U+U^2)\)。故在这档 \(H=O(1)\) 时，\(\delta_\alpha=o(1)\) 已足够。

特别在 Q1 的构造中再把第 3 节的 \(h\) 取小以使 \(A<1/4\)。Q17 的检验阈值可另取 \(h=3/4\)。取固定均匀边参考，\(\log(\alpha_e/\pi_e)\le A\beta+O(1)\)。于是 Q17–18 给出
\[
        \|\Pi K_>\Pi\|
             \le C\sqrt H\exp[-c\min(\beta,L/\beta)] .             \tag{Q19}
\]
在 \(\beta=o(L),\ H=O(1)\) 档，这给出一份真实 SKT6 例子，抽边均值不趋零、信息量与 \(\beta\) 同阶，而两头热窗仍趋零。若 \(\beta\asymp L\)，此估计未给该例的趋零结论。
