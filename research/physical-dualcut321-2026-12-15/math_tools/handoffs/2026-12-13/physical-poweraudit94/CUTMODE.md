# 扣除半盒可预测部分后仍有全部体积幂

沿用 [GROW](GROW.md) 的原格、指定提取和真实规范不变输入。
\(Y=A/a^2\)，\(P_u=\mathbf1_{(0,u]}(Y)\)，只在规范不变 \(L^2(\mu)\) 上计迹。
以下是**原格**条件期望与谱投影的联合下端。它没有假定两者对易。

## 1　可直接作热迹测试的算子

沿原轴 \(\alpha\) 在 \(0,R/2\) 两个格点超平面切开。
\(B_\alpha\) 为两张切片内全部切向链，剩余链分为两组 \(X_+,X_-\)。
法向链按其开边所处半盒归类。给定 \(B_\alpha\)，两组条件独立。
确实每个 Wilson 面都在一侧闭半盒内，边界面可给两侧各半。
记 \(\mathscr E_{\alpha,\pm}\) 为给定 \(B_\alpha,X_\pm\) 的条件期望，
\(\mathscr E_{\alpha,\partial}\) 为只给定 \(B_\alpha\) 的条件期望。
这些 \(\sigma\) 代数在确定性规范变换下保持，原测度不变，
故相应正交投影保持规范不变子空间。沿同轴有
\[
   \mathscr E_{\alpha,+}\mathscr E_{\alpha,-}
     =\mathscr E_{\alpha,-}\mathscr E_{\alpha,+}
     =\mathscr E_{\alpha,\partial}.
\]
定义
\[
 L_\alpha=(I-\mathscr E_{\alpha,+})(I-\mathscr E_{\alpha,-}),
 \qquad D=\tfrac14\sum_{\alpha=0}^3 L_\alpha,\quad
 J_h=\mathbf1_{[1-R^{-h},1]}(D),\quad h>0 .
\]
每个 \(L_\alpha\) 都正交投掉能写成两侧读数之和的全部部分。
各轴之间只用 \(0\le D\le I\)，且 \(D\) 杀掉常数。
在 \(J_h\) 的像上，每一侧都满足
\[
   \|\mathscr E_{\alpha,\pm} f\|_2^2
      \le\langle f,(I-L_\alpha)f\rangle
      \le 4R^{-h}\|f\|_2^2 .                                      \tag{K1}
\]

**结论。** 若某指定支撑相在 \((0,\Lambda)\) 有正谱，
每个固定的 \(k\ge2\) 和 \(h>0\) 都给出 \(c,\theta>0\)，使
\[
 \boxed{\quad
  \#\{\text{重数计的 }P_uJ_hP_u\text{ 本征值}\ge\theta\}
                   \ge c R^{4k},\qquad u=k\Lambda^2 .\quad}          \tag{K2}
\]
仍按所有充分大原盒、每盒所有充分深指定细化取值。
\(c,\theta\) 可依赖 \(k,h\) 和见证。(K2) 特别给
\(\operatorname{Tr}(J_hP_u)\ge c\theta R^{4k}\)，
又因 \(J_h\le\mathbf1\)，(K2) 推出原配置计数下端。
单个完全在某侧内部的局部词被对应 \(L_\alpha\) 消去，本证法须 \(k\ge2\)。

## 2　同一网的四向位置筛选

按 [GROW §2–4](GROW.md) 在网点 \(\mathcal T\) 上取实词 \(F_x\)，
\(|F_x|\le1\)，网宽 \(m\asymp R\)，点数 \(M=m^4\)。
各轴差分阶数改为固定 \(P\ge4,\ P>h/2\)。
原证中多付的固定系数吸入常数，(D4) 的衰减幂只会增加。
记 \(Q=\mathbf1_{[0,u]}(Y)\)，全部有序表列 \(F_I\) 的合成为 \(\mathcal F\)。
对于固定 \(k\) 有
\[
  \sum_I\|QF_I\|_2^2\ge b M^k,\qquad
              \|\mathcal F^*\mathcal F\|_{\rm HS}^2\le C M^k,
              \qquad b>0.                                         \tag{K3}
\]
先删掉有两点在任何一个轴上圆距不足 \(\delta R\) 的表。
由网距上下端，此比例至多 \(C_k(\delta+1/m)\)。
每项质量至多一，先取固定小 \(\delta\)，再取大 \(R\)，至少保留 \(bM^k/2\)。

对所有表用**同一个**随机平移，四轴独立均匀取实际格步。
每轴上前两个位置落在不同半盒的概率至少 \(2\delta-O(a/R)\)，
因为两点的较短圆距既大于等于 \(\delta R\) 又不超过 \(R/2\)。
存在一点到任一切面小于 \(\delta' R\) 的概率至多
\(4k\delta'+O(k a/R)\)。取 \(\delta'=\delta/(8k)\)，
则每轴两项同时成功的概率至少 \(\delta\)。
各表的 \(Q\) 质量在整体平移下精确不变，四轴同时成功的平均质量
至少 \(\delta^4 b M^k/2\)。取一份达到平均数的确定性平移，
只留四轴都成功的表为 \(\mathcal G\)，合成仍记为 \(\mathcal F_{\mathcal G}\)。
其 Gram 平方和仍受 (K3) 控制。此步无网宽整除格点数的要求。

## 3　条件投影的原圆反射式

固定好表和轴。把该表按半盒写成 \(F_I=A_+A_-\)。
两边都非空，每边都是若干支架完全在相应内部的词之积。
给定切面 \(B_\alpha=(x,y)\)，令 \(K(x,y)\) 为半圆长 \(R/2\) 的普通转移核，
\(K_{A_+}(x,y)\) 为带此半边插入的对应核。沿用首根归一和对称的边界半权。
真实格上的正核直接给
\[
 \mathbb E[A_+\mid B_\alpha]=K_{A_+}/K,\qquad
    d\mu_{B_\alpha}(x,y)=Z(R)^{-1} K(x,y)^2\,dx\,dy ,
\]
因而
\[
   \|\mathbb E[A_+\mid B_\alpha]\|_2^2
           =Z(R)^{-1}\|K_{A_+}\|_{\rm HS}^2
           =\mathbb E[(\theta_\alpha A_+)A_+] .                     \tag{K4}
\]
\(\theta_\alpha\) 为沿切面反射并共轭。沿相反方向同理。
在 (K4) 的普通原圆上标出 \(A_+\) 任一词及它的镜像。
每个标出的中心到原侧其它中心相隔至少 \(\delta R\)，
到镜侧任何中心相隔至少 \(2\delta' R\)。
两只标出词都有 \(P\) 阶该轴差分，反射只反转步长。
用 [MIRROR (M3)](MIRROR.md) 得 (K4) 至多 \(C R^{-2P}\)。
这里有限格原词的反射和每个实移位都沿原轴进行。

条件独立及 \(|A_\pm|\le1\) 给
\[
 \|\mathscr E_{\alpha,+}F_I\|_2
       =\|A_+\mathbb E[A_-\mid B_\alpha]\|_2\le C R^{-P},
 \qquad
 \|\mathscr E_{\alpha,-}F_I\|_2\le C R^{-P}.
\]
所以
\[
   \langle F_I,(I-D)F_I\rangle\le C R^{-2P},\qquad
                  \|(I-J_h)F_I\|_2^2\le C R^{h-2P}.                \tag{K5}
\]
整个 (K5) 都在对 \(Y\) 作投影之前使用。

## 4　夹算子与热迹

因 \(QJ_h=P_uJ_h\)，由 (K3)–(K5) 和直和空间的三角不等式，
对某 \(b'>0\) 有
\[
   \sum_{I\in\mathcal G}\|P_uJ_h F_I\|_2^2\ge b'M^k .
\]
记 \(V=\mathbf1_{[\theta,1]}(J_hP_uJ_h)\)，\(\theta=b'/2\)。
低于 \(\theta\) 的部分至多贡献 \(\theta M^k\)。
故
\[
 b'M^k/2\le \operatorname{Tr}(V\mathcal F_{\mathcal G}
                                      \mathcal F_{\mathcal G}^*)
    \le \sqrt{\operatorname{rank}V}
           \|\mathcal F_{\mathcal G}^*\mathcal F_{\mathcal G}\|_{\rm HS}.
\]
联立 (K3)，再用 \(J_hP_uJ_h\) 与 \(P_uJ_hP_u\) 非零谱同重，得到 (K2)。
它给低谱方向和 (K1) 所在子空间有固定大小的重叠。
这个论证不保证低本征向量本身也满足 (K1)。

取 \(n=\lceil R^h\rceil\) 并定义
\[
        \mathcal H_h(T)=\operatorname{Tr}\big(D^n e^{-TY}\big)\ge0 .
\]
有限格上的椭圆热算子为迹类。大 \(R\) 时 \(D^n\ge e^{-3}J_h\)，
所以任意固定 \(c_0>0\) 有
\[
        \mathcal H_h(c_0\log R)\ge c_k R^{k(4-c_0\Lambda^2)} .      \tag{K6}
\]
若有固定 \(h,c_0>0\)，在任意一条无界原盒列、各盒任意深的指定细化上，
能证 \(\mathcal H_h(c_0\log R)\le R^{b+o(1)}\) 且 \(b<\infty\)，
则有 \(\Delta_*\ge2/\sqrt{c_0}\)。确实，若有更低见证，
就取 \(4-c_0\Lambda^2>0\)，再取足够大的固定 \(k\) 使 (K6) 超出此幂。
同样的测试对单一轴 \(L_\alpha\) 的热迹也有效，
由 (K1) 或直接用 (K5) 的单轴版本即可。
**未得到真实 Wilson 原格所需上端**，这里仅缩小所需控制的部分。

## 5　单轴有逐样本非负的四角公式

固定 \(B=B_\alpha\)，按真实条件律独立重画两份 \(X_0,X_1\) 和
两份 \(Y_0,Y_1\) 作为正、负半盒，\(U_{ij}=(B,X_i,Y_j)\)。
给定 \(B\) 后四份半盒独立。对任意平方可积读数 \(f\)，
\[
   \mathbb E\left|\sum_{i,j=0}^1(-1)^{i+j} f(U_{ij})\right|^2
                      =4\|L_\alpha f\|_2^2 .
\]
实际展开时，同角给 \(\|f\|_2^2\)，共享一侧给对应条件期望平方和，
相对两角给边界条件期望平方和。
设 \(\widetilde p_T\) 为规范不变热核相对原 \(\mu\) 的密度，
可将整空间热核的一端作规范平均。
在有限格 \(T>0\) 时它有连续正半定版本，由半时刻的核平方可见。
于是
\[
 \operatorname{Tr}(L_\alpha e^{-TY})=
   \tfrac14\mathbb E\sum_{i,j,k,l=0}^1(-1)^{i+j+k+l}
                               \widetilde p_T(U_{ij},U_{kl}) .       \tag{K7}
\]
被积的带符号核和是逐样本非负的二次型。四向的 \(D^n\)
另需保留各次条件投影的作用次序，不能把 (K7) 四个均值相乘。

有限核对例取四维二点网 \(16\) 枚独立均匀符号，各位热流相关系数 \(r\in(0,1)\)。
每个 Walsh 单项式的 \(D\) 本征值等于其支撑跨越的轴数除以四。
当 \(R^{-h}<1/4\) 时，\(J_h\) 只保留四轴均跨越的单项式。
由容斥，所保留热迹为
\[
    \sum_{j=0}^4(-1)^j{4\choose j}2^j
                                  \big[(1+r)^{2^{4-j}}-1\big].
\]
其中二次项是 \(8r^2\)，对应八对对角点。
单轴若各侧含 \(m\) 枚符号，(K7) 等于 \(((1+r)^m-1)^2\)。
这两个恒等式只检查投影与重数。独立符号例不承担原场低能见证。

## 6　门槛还可缩到任意亚指数尺度

固定 \(k\ge2\) 和见证。实际上有一个 \(\gamma>0\)，
可把 (K2) 中的 \(J_h\) 换成
\[
             J_*=\mathbf1_{[1-e^{-\gamma R},1]}(D).                 \tag{K8}
\]
所用 \(\gamma\) 依赖 \(k\) 和见证。于是给定任意确定函数
\(n_R\to\infty,\ \log n_R=o(R)\)，(K6) 仍适用于 \(D^{\lceil n_R\rceil}\)，
且 \(\Delta_*\ge 2/\sqrt{c_0}\) 的判据不变。
例如 \(n_R=e^{R/\log R}\) 可事先选定。
这一步无需增大 (K3) 内原词的四阶差分，也无需把 \(Y\) 与 \(D\) 交换。

固定 (K3) 的四阶原词 \(F\)。取实际格步 \(1\le H_a\le2\)。
由 [MIRROR (M3)](MIRROR.md) 作用于两端，取四轴中距离最大的那一轴，
\[
 \big|\langle F,\tau_z F\rangle\big|\le C(1+|z|_\infty)^{-8}
\]
对 \(|z|_\infty\le R/2\) 成立。故对支撑在 \(|H_a v|_\infty\le R/8\)
的任意有限系数，按 Gram 矩阵的绝对行和有
\[
      \left\|\sum_{v\in\mathbb Z^4} d_v\,\tau_{H_a v}F\right\|_2^2
                            \le C_1\sum_v|d_v|^2 .                    \tag{K9}
\]
\(C_1\) 与所用的位移数无关。把 \(\mathbb Z^4\) 外壳的 \(O(j^3)\)
与 \((1+j)^{-8}\) 相乘即可验证可和性。

在每一轴上把 [FACTOR (F5)](FACTOR.md) 的差分 \(D_p\) 按
步长 \(2^\ell H_a,\ 0\le\ell<J\) 求平均，记结果为 \(T_\alpha\)。
其中心系数一，系数绝对和至多五，消去 \(0\) 到 \(2p-1\) 次全部位移矩。
各步长的侧节点不重合，因为 \(4j+1\) 为奇数。
因此单轴侧系数平方和不超过 \(16/J\)。
令 \(F'=\prod_{\alpha=0}^3 T_\alpha F\) 为四个平移算子的复合，
则 \(\|F'\|_\infty\le 5^4\)。只要最大单轴位移不超过 \(R/8\)，由 (K9)
\[
      \|F'-F\|_2^2\le C_1\big[(1+16/J)^4-1\big].
\]
令 \(F'_I\) 为各处都换成新词的乘积。逐项相减得
\[
        \|F_I'-F_I\|_2\le k5^{4(k-1)}\|F'-F\|_2.                   \tag{K10}
\]
先固定任意小 \(\varepsilon>0\)，取固定 \(J\) 使右端不超过 \(\varepsilon\)。
该选择对一切 \(p\) 都有效。

在第 2 节筛出的四向好表中，取 \(\rho=\delta' R/128\)，
\(p=\lfloor \kappa R\rfloor\)，\(\kappa>0\) 固定足够小，
使 \(2^{J-1}(4p-3)H_a\le\rho/2\)。
重新对 \(F_I'\) 使用 (K4)。所有词仍在其原半盒内部。
固定一边任一标出词，展开所有其它位移，只暂缓它在当前轴上的 \(T_\alpha\)。
它的中心到任何其它读数仍有至少 \(\delta'R\) 的余量。
由 [MIRROR (M2)–(M3)](MIRROR.md) 的实部矩形构造，
移动这一处原词的期望在半径 \(\rho\) 的圆盘解析且模至多一。
圆盘上的移位可在完整普通圆上定义，反射伙伴保持固定。
对标出词用零矩和 Taylor 余项，一次就给 \(10\,4^{-p}\)。
其余展开的系数绝对和至多 \(5^{8k}\)。故
\[
  \langle F'_I,(I-D)F'_I\rangle\le C_k4^{-p},\qquad
  \|(I-J_*)F_I\|_2
          \le \varepsilon+\big(C_k e^{\gamma R}4^{-p}\big)^{1/2}.
\]
取 \(0<\gamma<\kappa\log4\) 即可。
\(\varepsilon\) 先取小于 \((\delta^4 b/2)^{1/2}/4\)，
再按上述次序选 \(J,\kappa,\gamma\)。第 4 节的三角不等式仍保留固定正余量。
使用 (K3) 的 Gram 上端时始终用**旧列** \(F_I\)。
这就证明 (K8)，并避免要求扩展支架的列也有原网的平方和估计。

这个加强固定了每次所用的 \(k\)。
由于 \(\gamma\) 可能强烈依赖 \(k\)，不能据此宣称在 (K6) 的反推中
可预先采用任意固定正指数 \(n_R=e^{cR}\)。
