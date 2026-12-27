# 环重接可以直接用一个反射标签

给 [FOLD (43)](FOLD.md) 一个不经密度除法的加强。沿用该页 \(A,B,k,L,S,P,D\)，假定 \(L>0\)。令 \(C(x,y)=\sqrt{A(x,y)B(y,x)}\)，它是从第二空间到第一空间的 Hilbert–Schmidt 核，\(\|C\|_2^2=S\)。定义对合
\[
        \sigma\colon (x_i,y_i)_{i\in\mathbb Z/k}
            \longmapsto (x_{-i},y_{-i-1})_{i\in\mathbb Z/k}.
\]
它只重排墙的坐标，无需逆转任何墙内时间、边方向或标签。记 \(P_-=\sigma_*P\)。则
\[
   \boxed{\displaystyle
     \operatorname{Aff}(P,P_-)=
        \frac{\operatorname{Tr}(CC^*)^k}{L}\le\frac{S^k}{L},\qquad
     \frac{S^k}{L}\ge
        \max\left\{0,1-\frac{{\rm JS}(P,P_-)}{\log 2}\right\}.}      \tag{62}
\]
此外，对任意 \(\sigma\) 不变的参考律 \(D_0\)，
\[
 {\rm JS}(P,P_-)\le D_{\rm KL}(P\Vert D_0),\qquad
 \operatorname{Aff}(P,P_-)\ge 1-\|P-D_0\|_1 .                       \tag{63}
\]
这里 \(\|\cdot\|_1\) 不含一半因子。特别可取原单墙边缘的乘积 \(D\)。

逐项求根：反射后 \(y_i\) 接向 \(x_{i+1}\) 的权改成 \(A(x_{i+1},y_i)\)，另一份改成 \(B(y_i,x_i)\)。所以乘积根核为
\(\prod_i C(x_i,y_i) C(x_{i+1},y_i)/L\)。
由非负 Fubini、Hilbert–Schmidt 乘法和正谱幂和得到首式。若 \(S=0\)，反射两律必互奇异，此时无须归一化 \(C\)。若 \(S>0\)，还可保留因子
\(\sum_j(s_j(C)^2/S)^k\)，其中 \(s_j\) 为奇异值。

对后式，从两律等先验发一枚公平位，末观测的混合律为 \(M\)，其后验概率为 \(p\)。令
\(h(p)=-p\log p-(1-p)\log(1-p)\)，约定 \(0\log0=0\)。有
\[
   {\rm JS}=\log2-E_M h(p),\qquad
   \operatorname{Aff}=E_M\,2\sqrt{p(1-p)},\qquad
   h(p)\le(\log2)\,2\sqrt{p(1-p)} .
\]
后一标量式可把 \(p\) 写成 \((1+\tanh x)/2,\ x\ge0\)。熵除以 \(2\sqrt{p(1-p)}\) 的导数为
\(\sinh x\log(2\cosh x)-x\cosh x\)，非正，因为
\(x\coth x-\log(2\cosh x)\) 从 \(1-\log2\) 下降到零。导数符号用 \(\tanh x\le x\)。端点取连续极限。
(63) 第一式在散度有限时精确再加 \(D_{\rm KL}(M\Vert D_0)\) 就是等号。第二式用亲和度至少为重叠质量，继以三角不等式。

## 直接申请的误差

记 (48) 中上一矩形的存活率为 \(p_{\rm old}\)。每一墙对所有其它墙的增量按 (50) 以后那条散度式，合计
\[
 D_{\rm KL}(P\Vert D)\le
          2k\left(-2\log p_{\rm old}+\sum_{i>m}e_i\right).
\]
用 (62)–(63) 给 (52)，在原 \(k\) 次方上只损失这项除以 \(\log 2\)。还可先取 \(k\) 次根再换对数。令 \(v=-\log p_{\rm old}\)，
\(\theta=2k(2v+\sum e_i)/\log 2\)。若 \(\theta<1\)，则
\[
 -\log p_{\rm new}\le
  \sum\eta^{\rm new}_i+
   \frac{v-\sum\eta^{\rm old}_i-\log(1-\theta)}{k}.                \tag{64}
\]
例如 \(\theta\le1/2\) 时右边至多
\(\sum\eta^{\rm new}_i+v/k+4(2v+\sum e_i)/\log 2\)。
各盒中真正的许可相同，参照核所扣的 \(\eta\) 允许不同。此估计能处理固定有限次缩短。对 \(k\) 无界或反复缩短时仍需核实 \(\theta\)、壁间距、单步误差和末层条件化成本。

## 反例与检验

取两种墙都只有两个状态，\(A=B\) 为交换矩阵，则每一完整段的转移为恒等，\(L=2,S=2\)。若 \(A\) 为恒等、\(B\) 为交换，偶数 \(k\) 有 \(L=2,S=0\)。此时两律可被完全区分，\({\rm JS}=\log2\)，未经估计不能删除这一项。两例均用计数测度，换成概率底时 \(S^k/L\) 不变。另在 \(A=B=\operatorname{diag}(3,1), k=2\) 下，\(\operatorname{Aff}=1\) 但 \(S^k/L=100/82\)。因此反射费用只给所需方向。

与第 91 轮 [RECTANGULAR (E6)](../../2026-12-13/physical-renorm91/RECTANGULAR.md) 的关系在于几何平均核。此处读**给定全粗场后的、各精度层合成的完整墙**。不需要辅助转移自伴，也不需要估计物理带内时间倒序误差。若带有横向半移，\(B\) 含这一次平移，(62) 对这一非对称核仍逐项成立。
