# 附录 VS　平坦 Wilson 三阶顶角和双横向分量

本附录计算两件事。第一是实际 Wilson 作用在全平坦背景沿协变常向量的一阶 Hessian 变分，保留全部格动量。第二是求解由该顶角给出的常系数 Sylvester 方程并同时核对规范 Ward 约束。后者的假设明确列在 VS.2。将有限温度的真实构型 Hessian 投影到这个方程，需要另行估计其余项。

## VS.1　平行标架和精确格顶角

使用 [HS.5](../wilson-ward-2026-12-21/Ward_symmetric.md) 的列与行约定。令 $W=\sum_p\Re P_p$，$\Re=\tfrac12\operatorname{Tr}$，$H=\operatorname{Hess} W$，$K=-H$。在全平坦无限格平凡化，写 $h_i\in\mathfrak{su}(2)$ 为沿 $i$ 轴恒定的左乘速度，$\dot U=h_iU$。四个 $h_i$ 不必相互对易。用
$$
 C(v)u=[u,v],\qquad C(v)^*=-C(v),\qquad
 \langle C(v),C(w)\rangle_{\rm HS}=8v\cdot w.
$$
物理方向指标 $i,j$ 从 1 到 4。每个矩阵元仍作用于三个颜色。格点 $x$ 和边中点 $b_{x,i}=x+\widehat i/2$ 的输入平面波分别取 $\exp(-\mathrm i k\cdot x)$ 和 $\exp(-\mathrm i k\cdot b_{x,i})$。定义
$$
 \begin{aligned}
 p_i&=2\sin(k_i/2),\quad m_i=\cos(k_i/2),\quad d=\sum_i p_i^2,\\
 Q_i&=m_i C(h_i),\quad S=\sum_i p_iQ_i,\quad
 P=I-pp^\top/d,\quad L=I-P .
 \end{aligned}
 \tag{VS1}
$$
$P,L$ 是边方向投影，与颜色恒等矩阵作张量积。涉及 $1/d$ 时先取 $k\ne0$。规范生成元 $D_A\xi=\xi_x-\operatorname{Ad}_{U_{x,i}}\xi_{x+\widehat i}$ 在单位背景的符号为 $\mathrm i p_i$，两端颜色平均的符号为 $m_i$。

**求导时固定什么。** 取原边测地线 $U_{x,i}(t)=\exp(t h_i)$。在乘法标架中沿它平行移动一个输入 $u_{x,i}$ 后，速度系数是 $\operatorname{Ad}_{\exp(t h_i/2)}u_{x,i}$。等价地，测地试探写成
$$
 U_{x,i}(t,\epsilon)=
 \exp(t h_i/2)\exp(\epsilon u_{x,i})\exp(t h_i/2).
$$
这是双不变度量的 Levi-Civita 平移。用未经移动的左乘系数直接微分会遗漏半边贡献。每个面 $P_{ij}(t)=1+O(t^2)$，所以沿 $t$ 到一阶，单面 $K^p$ 是其乘积微分的 Gram 型。确实该单面测地二阶导数在负号后等于 $\Re P_p$ 乘乘积速度平方，加一个由 $\operatorname{Im}P_p$ 控制的二次项，其常数仅取决于四条边。

在面中心读出乘积速度，把面起点颜色再作用 $\operatorname{Ad}_{\exp(-t(h_i+h_j)/2)}$，不改变 Gram 型。此时 $i$ 方向的两项为
$$
 \left(e^{\mathrm i k_j/2} e^{-t\operatorname{ad} h_j/2}
       -e^{-\mathrm i k_j/2}e^{t\operatorname{ad} h_j/2}\right)u_i
  =(\mathrm i p_j+t Q_j)u_i+O(t^2),
$$
其中 $\operatorname{ad} h_j=-C(h_j)$。$j$ 方向贡献为互换两指标再取负。换序误差是 $O(t^2)$。设 $A_j=\mathrm i p_j+tQ_j$，每面到一阶即为 $A_j u_i-A_i u_j$。故
$$
 \widehat K_{ij}(t)=-\delta_{ij}\sum_\ell A_\ell^2+A_j A_i+O(t^2).
$$
在平坦驻点 $dW=0$，协变三阶导数完全对称。交换导数的曲率项乘 $dW$ 而消失。因此不论把 $h$ 收缩到哪一槽，真实顶角均为
$$
 \boxed{\qquad
 \widehat K(0)=dP,\qquad
 B_{ij}:=\widehat{(\nabla_hH)}_{ij}
 =\mathrm i(2\delta_{ij}S-Q_i p_j-p_i Q_j).
 \qquad}
 \tag{VS2}
$$
特别地 $P B P=2\mathrm i P S$，$L B L=0$。乘 $\mathrm i p$ 得 $B(\mathrm i p)=dP Q$，即变分与规范约束的相容条件。这里 $Q$ 视为从一个颜色到四个边颜色的列。

## VS.2　由顶角决定的对称响应

考虑沿平移差对角化的块核 $T$，其物理空间转置对称性为 $T_{ef}=T_{fe}^\top$。给定常系数关系
$$
 (dP)\widehat T+\widehat T(dP)=B,\qquad
 \widehat T(\mathrm i p)=Q,\qquad \widehat T^*=\widehat T .
 \tag{VS3}
$$
第二式是梯度场的竖直 Ward 条件。第一式由只保留平坦 Hessian 两侧的主算子和（VS2）顶角得到。它单独不约束 $L\widehat T L$。双横向块 $P\widehat T P$（简称 TT）只依赖第一式。两个条件合用，对 $k\ne0$ 有唯一解
$$
 \boxed{\begin{aligned}
 P\widehat T P&=\frac{\mathrm i}{d}P S ,\\
 \widehat T_{ij}
 &=-\frac{\mathrm i}{d}(Q_i p_j+p_i Q_j-\delta_{ij}S).
 \end{aligned}}\tag{VS4}
$$
证明是对 TT 块除以 $2d$，对单横向块除以 $d$，对右纵向块用 $\widehat T L=-\mathrm i Qp^\top/d$，左纵向取伴随。也可直接代入。该解为实空间实核，关于 $k$ 的奇性和关于颜色的反对称性恰好补偿。单个坐标频率加 $2\pi$ 时，相关半格相位与 $Q_i,p_i$ 的变号抵消。

若 $T_{\rm HS}$ 取（HS8）构造的对称 Ward 核，则
$$
 \widehat T-\widehat T_{\rm HS}
 =\frac{2\mathrm i}{3d} P S,\qquad
 P\widehat T P=3P\widehat T_{\rm HS}P .
 \tag{VS5}
$$
因此纵向与混合块已经相同，差全在双横向块。（HS8）的对称 Ward 核不满足（VS3）第一式的 TT 部分，除非在所考察动量上 $S=0$。仅用（VS3）第一式的余差 $\mathcal R=(dP)\widehat T+\widehat T(dP)-B$，可精确写出 TT 误差 $P\mathcal R P/(2d)$。这说明向小动量延伸需要付出逆平方损失。

## VS.3　远场和各方向对数系数

对 $k\to0$，主齐次项为
$$
 \widehat T_{ij}(k)=
 -\mathrm i\,\frac{k_j C(h_i)+k_i C(h_j)-\delta_{ij}C(\sum_\ell k_\ell h_\ell)}{|k|^2}
 +O(|h||k|),\qquad |h|^2=\sum_i|h_i|^2 .
$$
取此可积格符号的 Fourier 反演，不另加零动量分布。写 $z=b_f-b_e$，$r=|z|$，$n=z/r$，$q=\sum_i n_i h_i$。用 $(-\Delta)^{-1}(z)=(4\pi^2r^2)^{-1}$，有
$$
 T_{ef}=\int_{[-\pi,\pi]^4}e^{\mathrm i k\cdot z}\widehat T_{ij}(k)\frac{d^4k}{(2\pi)^4}
 =\frac{C(n_j h_i+n_i h_j-\delta_{ij}q)}{2\pi^2r^3}
   +O(|h|r^{-5}).
 \tag{VS6}
$$
理由是余项原点附近的 $\alpha$ 阶导数至多 $C_\alpha |h||k|^{1-|\alpha|}$，在半径 $\lambda$ 的二进环带分部得到 $C_N|h|\lambda^5(1+\lambda r)^{-N}$，对环带求和即 $O(|h|r^{-5})$。主齐次项去掉高频截断的误差按 $\lambda^3(1+\lambda r)^{-N}$ 求和，在 $r\ge1$ 任意阶衰减。其余远离原点的部分因半格相位满足周期匹配，同样可反复分部。

角因子满足
$$
 \sum_{i,j}|n_j h_i+n_i h_j-\delta_{ij}q|^2=2|h|^2+2|q|^2 .
$$
单位三球上 $\fint|q|^2=|h|^2/4$，$\fint n_s^2|q|^2=(|h|^2+2|h_s|^2)/24$。将格和与积分比较，每个轴对的半格偏移只带来 $O(|h|^2)$ 误差，因主项乘距离平方后的一阶导数为 $O(|h|^2 r^{-5})$。计入颜色因子 8 和球面积 $2\pi^2$，每个格点 $x$ 计四个输出 $e=(x,i)$，所有输入均按有序边对求和，得到
$$
 \boxed{\begin{aligned}
 \sum_i\sum_{f:\,r\le R}(1+r^2)\|T_{ef}\|_{\rm HS}^2
   &=\frac{10}{\pi^2}|h|^2\log R+O(|h|^2),\\
 \sum_i\sum_{f:\,r\le R} z_s^2\|T_{ef}\|_{\rm HS}^2
   &=\frac{7|h|^2+2|h_s|^2}{3\pi^2}\log R+O(|h|^2).
 \end{aligned}}\tag{VS7}
$$
第二式对四个 $s$ 求和恢复第一式的对数项。即使 $h_4=0$，时间方向的系数仍为 $7|h|^2/(3\pi^2)$。前稿（HS9）的径向主系数为 $8/\pi^2$，差额来自（VS5）加入的 TT 约束。

**适用边界。** 以上给出全平坦 Wilson 顶角和常系数解，不声称真实后验逐构型满足（VS3）。若从源外方程对构型求导，还会出现构型导数、几何曲率、局部化及非平坦误差。若是先取协变平均再求解，需独立证明该平均保留顶角与 Ward 条件，并排除未控制的余差对相应尺度的贡献。零动量处不能在有限环面上直接除以 $d$。本附录使用无限平坦格的紧支规范试探。

复算见 [verify_vertex_symbol.py](verify_vertex_symbol.py)。脚本直接用四元数矩阵和每张面的四条有序边计算 12 维 Hessian，再沿平行标架作一次中心差分。另核验各投影、规范符号、角积分。检查不含后验抽样。
