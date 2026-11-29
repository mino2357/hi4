//! 熱物性（段階 1a：比熱が一定の単一の気体）．
//! `docs/model/eq-thermo.md` の E-H01〜E-H07 を，単一の気体の形（$e = c_v T$，$R$，$\gamma$ は一定）で使う．

/// 比熱が一定の単一の気体．
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// 比熱比 $\gamma$（E-H05．単一の気体では一定）
    pub gamma: f64,
    /// 気体定数 $R$ [J/(kg·K)]（E-H02．単一の気体では一定）
    pub r: f64,
    /// 粘性係数 $\mu$ [Pa·s]
    pub mu: f64,
    /// Prandtl 数
    pub pr: f64,
}

impl Gas {
    /// 空気（説明のための値：$\gamma = 1.4$，$R = 287$ J/(kg·K)，$\mu = 1.8\times10^{-5}$ Pa·s，$Pr = 0.71$）．
    pub fn air() -> Self {
        Gas { gamma: 1.4, r: 287.0, mu: 1.8e-5, pr: 0.71 }
    }

    /// E-H04：定積比熱．
    #[inline]
    pub fn cv(&self) -> f64 {
        self.r / (self.gamma - 1.0)
    }

    /// 定圧比熱 $c_p = c_v + R$．
    #[inline]
    pub fn cp(&self) -> f64 {
        self.cv() + self.r
    }

    /// E-H01：温度（内部エネルギーからの逆算．単一の気体では $T = e/c_v$）．
    #[inline]
    pub fn temperature(&self, e: f64) -> f64 {
        e / self.cv()
    }

    /// E-H03：状態方程式 $p = \rho R T$（$e$ から：$p = (\gamma - 1)\rho e$）．
    #[inline]
    pub fn pressure(&self, rho: f64, e: f64) -> f64 {
        (self.gamma - 1.0) * rho * e
    }

    /// 比内部エネルギー $e = p/((\gamma-1)\rho)$（E-H03 の逆）．
    #[inline]
    pub fn energy(&self, rho: f64, p: f64) -> f64 {
        p / ((self.gamma - 1.0) * rho)
    }

    /// E-H06：音速 $a = \sqrt{\gamma p/\rho}$．
    #[inline]
    pub fn sound(&self, rho: f64, p: f64) -> f64 {
        (self.gamma * p / rho).sqrt()
    }

    /// E-H07：比全 enthalpy $H = E + p/\rho$．
    #[inline]
    pub fn total_enthalpy(&self, rho: f64, u: f64, p: f64) -> f64 {
        self.energy(rho, p) + 0.5 * u * u + p / rho
    }
}
