# 第 328 轮　按横动量定位最低根，并计数窄窗内的纵动量

2026-12-31。沿 [#327](math_tools/handoffs/2026-12-15/physical-secondlog327/README.md) 的四维各向同性基本表示 \(SU(2)\) Wilson 普通 S1 同历史、P1 全零近零堆积反设。固定充分大的 \(m\)，这次 \(Y/T\) 在正紧段，\(T\) 为下穿峰的长时。有限有理形状、真平移及所需整步和斜切偶步先对齐，沿原史加细扩盒，再在同层实表取极限，最后升物理层。用完整 Gauss 迹、同一四体积减法与指定支撑相。

## 可检验的结论

在长空间 \((Y,1,1)\) 按横向两整数 \(\ell=L\) 固定一行，只保留 \((k,\ell)\ne0\)。记 \(H=\log Y,\ W=Y\sqrt H,\ d_i=aY-\mu_i,\ d_L=\min_{i\in I_L} d_i\)。这里 \(a=A(1)\) 来自换轴，换成真实首根还须控制 \(YB(1)\)。

- [Omni (1)–(4)](math_tools/handoffs/2026-12-15/physical-omni328/Omni.md) 给 \(\sum_L e^{-d_L}\ll1/W\)。若最低纵非零根为 \(d_*\)，则任意双横空间缝中，固定前 \(K\) 份外或非平凡角色的每份都满足 \(d_i^\psi\ge\min(d_*,A H)-O_A(H/Y)\)。同页给出只读两个热幂的判别式。
- [Difference](math_tools/handoffs/2026-12-15/physical-omni328/Difference.md) 用高阶差分在整数等差列上控制模数比的共整除误差。[Edge (E8)–(E9)](math_tools/handoffs/2026-12-15/physical-omni328/Edge.md) 取固定 \(A>1,\ d_L\le AH\)，给 \(C_A H^3/Y^2\le\delta\le1/H\) 的整段下界
\[
 \#\{i\in I_L:d_i-d_L\le\delta\}\ge c_A Y\sqrt{H\delta},\quad
 \#\{k_i:i\in I_L,\ d_i-d_L\le\delta\}\ge c_A Y\sqrt{\delta/H}.
\]
  这同时排除了少量纵整数只靠大重数承担该窄窗的情形。最下端仍需要至少对数多个不同纵整数。
- [Entropy (E1)](math_tools/handoffs/2026-12-15/physical-omni328/Entropy.md) 对另一张删平台及全零批后的真余表，在总质量有固定正下界时给
\(H(k\mid\ell)\ge\log Y+A_{\rm ent}-O(\log H/H)\)，
其中 \(A_{\rm ent}>0.52693303\) 是单位带宽非负密度的微分熵下确界。此处保留每个横向标签，未加对横自由度的熵假设。

## 边界与复算

仍须另排全零平台堆积。紧致 \(U(1)\) 或三色 Maxwell 的平坦角、通量与同史峰输入须独立检验，方盒 \(x=Y\) 的 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 先令 \(x\to\infty\) 则为零。Banks–Zaks 和热边界 \(\mathcal N=4\) 共形谱若在固定形状同比放大下有界，缺少本轮无界支。固定 \(Z_c=1/T_c\) 的三维 Ising 临界几何不随这四边同比放大。未给出原作用低温费用或正质量隙。

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。三组程序分别检查 [逐行估计](math_tools/handoffs/2026-12-15/physical-omni328/omnicheck.py)、[整数与缩窗](math_tools/handoffs/2026-12-15/physical-omni328/edgecheck.py)、[条件熵](math_tools/handoffs/2026-12-15/physical-omni328/entropycheck.py)，含有限精确算术与浮点采样。[Audit.lean](math_tools/handoffs/2026-12-15/physical-omni328/Audit.lean) 只核 28 条标量式。积分极限、核截断及同史输入尚未形式化。无新增生产链。沿用 12 月 31 日的外部筛选，本轮没有引入新外部前提。
