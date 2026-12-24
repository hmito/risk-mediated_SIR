// [[Rcpp::plugins(cpp20)]]   

#include <Rcpp.h>
#include <cmath>
#include <numeric>
#include <limits>
#include <algorithm>
#include <iterator>
#include <utility>
#include "hmLib/numeric/nelder_mead_minima.hpp"
#include "hmLib/exceptions.hpp"
using namespace Rcpp;
// NB1: E[Y]=mu, Var[Y]=mu*(1+1/r), size=mu*r.
struct negative_binomial1_nloglk {
    double r;
    explicit negative_binomial1_nloglk(double r_) : r(r_) {}
    double term(double y, double mu) const {
        const double inf = std::numeric_limits<double>::infinity();
        if(!std::isfinite(y) || y < 0 || std::floor(y) != y ||
           !std::isfinite(mu) || mu < 0 || !std::isfinite(r) || r <= 0) return inf;
        if(mu == 0.0) return y == 0.0 ? 0.0 : inf;
        const double size = mu*r;
        if(!std::isfinite(size) || size <= 0.0) return inf;
        const double v = -R::dnbinom_mu(y, size, mu, 1);
        return std::isfinite(v) ? v : inf;
    }
    template<class Obs, class Pred, class Out>
    double value(Obs& y, Pred& mu, Out out) const {
        if(y.size() != mu.size()) return std::numeric_limits<double>::infinity();
        double ans = 0.0;
        for(std::size_t i=0; i<mu.size(); ++i){
            const double v = term(y[i], mu[i]);
            *out++ = v;
            ans += v;
        }
        return ans;
    }
    template<class Obs, class Pred>
    double operator()(Obs& y, Pred& mu) const {
        if(y.size() != mu.size()) return std::numeric_limits<double>::infinity();
        double ans = 0.0;
        for(std::size_t i=0; i<mu.size(); ++i) ans += term(y[i], mu[i]);
        return ans;
    }
};

inline const double zeta_max = std::log(15.0);
namespace lambdaSIR{
	namespace Ox6{
struct SIdata{
	std::vector<double> S;
	std::vector<double> E;
	std::vector<double> I;
	std::vector<double> J;
	std::vector<double> C;
	std::vector<double> K;

	std::vector<double> Environment;
	std::vector<double> Intervention;
	std::vector<double> Behaviour;
	std::vector<double> Mobility;
	std::vector<double> beta;
	void reserve(unsigned int size){
		S.reserve(size);
		E.reserve(size);
		I.reserve(size);
		J.reserve(size);
		C.reserve(size);
		K.reserve(size);
		Environment.reserve(size);
		Intervention.reserve(size);
		Behaviour.reserve(size);
		Mobility.reserve(size);
		beta.reserve(size);
	}
	void record(double S_, double E_, double I_, double J_,double C_,double K_, double Environment_,double Intervention_, double Behaviour_, double Mobility_, double beta_){
		S.push_back(S_);
		E.push_back(E_);
		I.push_back(I_);
		J.push_back(J_);
		C.push_back(C_);
		K.push_back(K_);
		Environment.push_back(Environment_);
		Intervention.push_back(Intervention_);
		Behaviour.push_back(Behaviour_);
		Mobility.push_back(Mobility_);
		beta.push_back(beta_);
	}
};

std::vector<double> weeklyCfromSI(const SIdata& SI, double totalpop,unsigned int prefitdays){
	std::vector<double> weeklyC((SI.C.size()-1-prefitdays)/7, 0.0);
	for(unsigned int i = 0; i< weeklyC.size(); ++i){
		for(unsigned int j =0; j<7; ++j){
			weeklyC[i] += SI.C[i*7 + j+prefitdays];
		}
		weeklyC[i] *= totalpop;
	}
	return weeklyC;
}

SIdata generateSIdata(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double zeta23, double p, double n, double ka, double kb, double hA, double hB, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	unsigned int step_per_day, unsigned int maxdays){
	if(rho > 28 || OxfordSI.size() != maxdays+1+28)
		Rcpp::stop("Invalid policy lag or SI history length");
	if(!std::isfinite(zeta12) || !std::isfinite(zeta23) ||
	   zeta12 < 0 || zeta23 < 0 || zeta12+zeta23 > zeta_max*(1+1e-12))
		Rcpp::stop("Invalid detection-rate change");
	SIdata data;

	data.reserve(maxdays+1);

	double dt = 1.0/step_per_day;

	double S = 1-I0;
	double E = 0;
	double I = I0;

	double C_sum = 0;
	double OxSI_sum = 0;

	double beta = beta0;

	hmLib_assert_any(OxfordSI.size() == maxdays+1+28, "OxfordSI size must be equal to maxdays + 1+ 28 for pre-observation period");
	hmLib_assert_any(AbsHumidity.size() == maxdays+1, "AbsHumidity size must be equal to maxdays+1");
	hmLib_assert_any(GoogleMobility.size() == maxdays+1, "GoogleMobility size must be equal to maxdays+1");

	double zeta1 = std::exp(-zeta12-zeta23);
	double zeta2 = std::exp(-zeta23);
	for(unsigned int i =0; i <= maxdays*step_per_day; ++i){
		if(i%step_per_day == 0){
			unsigned int day = i/step_per_day;

			// new infection cases in the focal day
			double J = 0.0;
			if(data.S.size() == 0){
				// initial day
				J = I0;
			}else{
				J = data.S.back() - S;
			}

			// calculate new reported cases
			double zeta = 1.0;
			if(OxfordSI_H2[day+28]==1){
				zeta = zeta1;
			}else if(OxfordSI_H2[day+28]==2){
				zeta = zeta2;
			}
			double C = zeta * J * ICdelay[0];
			for(unsigned int delay = 1; delay<ICdelay.size(); ++delay){
				if(day < delay){
					break;
				}
				double zeta = 1.0;
				if(OxfordSI_H2[day-delay+28]==1){
					zeta = zeta1;
				}else if(OxfordSI_H2[day-delay+28]==2){
					zeta = zeta2;
				}
				C += zeta * data.J[day - delay] * ICdelay[delay];
			}
			C_sum += C;
			double K = ka*C_sum + kb;

			// past reported cases for decision-making
			double C_tau = 0;
			double K_tau = 0;
			if(day < tau){
				C_tau = 0;
				K_tau = kb;
			}else{
				if(tau == 0){
					C_tau = C;
					K_tau = K;
				}else{
					C_tau = data.C[day - tau];
					K_tau = data.K[day - tau];
				}
			}

			// Behaviour is evaluated as a numerically stable logistic function.
			double Behaviour = 1.0;
			if(p != 0.0){
				if(C_tau == 0.0 && K_tau > 0.0){
					Behaviour = 1.0;
				}else if(K_tau == 0.0 && C_tau > 0.0){
					Behaviour = 1.0 - p;
				}else if(C_tau > 0.0 && K_tau > 0.0){
					double x = n*(std::log(C_tau)
								- std::log(K_tau));

					double frac;
					if(x >= 0.0){
						double e = std::exp(-x);
						frac = 1.0/(1.0 + e);
						
					}else{
						double e = std::exp(x);
						frac = e/(1.0 + e);
					}
					Behaviour = 1.0 - p*frac;
				}
			}

			// Use the observed SI history before simulation day 0.
			double OxSI = OxfordSI[day+28-rho];
			OxSI_sum += OxSI;
			// Reparameterization: ha = 1/hA, hb = hB/hA.
			double Intervention = 1.0;
			if(OxSI > 0.0){
				const double denom = hA + hB*OxSI_sum;
				Intervention = (denom == 0.0) ? 0.0 : std::exp(-OxSI/denom);
			}

			double Mobility = std::exp(- ga*(1.0 - GoogleMobility[day]/100.0));
			if(ga==0) Mobility = 1.0;

			double Environment = std::exp(- 0.02*AbsHumidity[day]);

			beta = beta0*Environment*Intervention*Behaviour*Mobility;
			if(!std::isfinite(beta) || beta < 0.0){
				beta = std::numeric_limits<double>::quiet_NaN();
			}

			data.record(S,E,I,J,C,K,Environment,Intervention,Behaviour,Mobility,beta);
		}

		double dS = - beta * S * I;
		double dE = beta * S * I  - epsilon*E;
		double dI = epsilon*E - gamma*I;

		S += dS*dt;
		E += dE*dt;
		I += dI*dt;
	}

	return data;
}
	}
}
inline constexpr double beta0_max = 20.0;

inline constexpr double n_max = 100.0, ka_max = 10.0, kb_min = 1e-8, kb_max = 0.01;
inline constexpr double hA_max = 100000.0, hB_max = 1000.0, I0_max = 1.0;
inline constexpr double r_max = 1e10;

// Transform a bounded parameter to/from the real line.
inline double encode_bounded(double x, double hi){
    return std::log(x) - std::log(hi-x);
}
inline double decode_bounded(double z, double hi){
    if(z >= 0.0) return hi/(1.0 + std::exp(-z));
    const double e = std::exp(z);
    return hi*e/(1.0 + e);
}

// Z3: bounded total and log-ratio, retaining a tiny component without cancellation.
inline std::pair<double,double> decode_zetas(double total_z, double split_z){
    const double total = decode_bounded(total_z, zeta_max);
    const double small = decode_bounded(-std::abs(split_z), total);
    return split_z >= 0.0 ? std::make_pair(total-small, small) : std::make_pair(small, total-small);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_run(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double zeta23, double p, double n, double ka, double kb, double hA, double hB, double ga, double I0,
	Rcpp::NumericVector OxfordSI,Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	unsigned int step_per_day, unsigned int maxdays){
	using namespace lambdaSIR::Ox6;
	SIdata SI = generateSIdata(tau, rho,
		beta0, epsilon, gamma, zeta12, zeta23, p, n, ka, kb, hA, hB, ga, I0,
		OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
		step_per_day, maxdays);

	return Rcpp::List::create(
		Rcpp::Named("S") =Rcpp::NumericVector(SI.S.begin(),SI.S.end()),
		Rcpp::Named("E") =Rcpp::NumericVector(SI.E.begin(),SI.E.end()),
		Rcpp::Named("I") =Rcpp::NumericVector(SI.I.begin(),SI.I.end()),
		Rcpp::Named("J") =Rcpp::NumericVector(SI.J.begin(),SI.J.end()),
		Rcpp::Named("C") =Rcpp::NumericVector(SI.C.begin(),SI.C.end()),
		Rcpp::Named("K") =Rcpp::NumericVector(SI.K.begin(),SI.K.end()),
		Rcpp::Named("Environment") =Rcpp::NumericVector(SI.Environment.begin(),SI.Environment.end()),
		Rcpp::Named("Intervention") =Rcpp::NumericVector(SI.Intervention.begin(),SI.Intervention.end()),
		Rcpp::Named("Behaviour") =Rcpp::NumericVector(SI.Behaviour.begin(),SI.Behaviour.end()),
		Rcpp::Named("Mobility") =Rcpp::NumericVector(SI.Mobility.begin(),SI.Mobility.end()),
		Rcpp::Named("beta") =Rcpp::NumericVector(SI.beta.begin(),SI.beta.end())
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_eval(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double zeta23, double p, double n, double ka, double kb, double hA, double hB, double ga, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays){
	using namespace lambdaSIR::Ox6;
	SIdata SI = generateSIdata(tau, rho,
		beta0, epsilon, gamma, zeta12, zeta23, p, n, ka, kb, hA, hB, ga, I0,
		OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
		step_per_day, (realC.size()*7+prefitdays));

	auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

	using evaluator = negative_binomial1_nloglk;
	std::vector<double> nloglkseq;
	evaluator Evaluator(r);
	double nloglk = Evaluator.value(realC, predC,std::back_inserter(nloglkseq));

	std::vector<double> t;
	for(int i =0; i<= (realC.size()*7+prefitdays); ++i){
		t.push_back(static_cast<int>(i-prefitdays)/7.0);
	}

	return Rcpp::List::create(
		Rcpp::Named("eval") = nloglk,
		Rcpp::Named("each_eval") = Rcpp::NumericVector(nloglkseq.begin(), nloglkseq.end()),
		Rcpp::Named("obs") = Rcpp::NumericVector(realC.begin(), realC.end()),
		Rcpp::Named("est") =Rcpp::NumericVector(predC.begin(),predC.end()),
		Rcpp::Named("t") =Rcpp::NumericVector(t.begin(),t.end()),
		Rcpp::Named("S") =Rcpp::NumericVector(SI.S.begin(),SI.S.end()),
		Rcpp::Named("E") =Rcpp::NumericVector(SI.E.begin(),SI.E.end()),
		Rcpp::Named("I") =Rcpp::NumericVector(SI.I.begin(),SI.I.end()),
		Rcpp::Named("J") =Rcpp::NumericVector(SI.J.begin(),SI.J.end()),
		Rcpp::Named("C") =Rcpp::NumericVector(SI.C.begin(),SI.C.end()),
		Rcpp::Named("K") =Rcpp::NumericVector(SI.K.begin(),SI.K.end()),
		Rcpp::Named("Environment") =Rcpp::NumericVector(SI.Environment.begin(),SI.Environment.end()),
		Rcpp::Named("Intervention") =Rcpp::NumericVector(SI.Intervention.begin(),SI.Intervention.end()),
		Rcpp::Named("Behaviour") =Rcpp::NumericVector(SI.Behaviour.begin(),SI.Behaviour.end()),
		Rcpp::Named("Mobility") =Rcpp::NumericVector(SI.Mobility.begin(),SI.Mobility.end()),
		Rcpp::Named("beta") =Rcpp::NumericVector(SI.beta.begin(),SI.beta.end())
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_fullZ2( unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double p, double n, double ka, double kb, double hA, double hB, double I0,double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;
	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), std::log(zeta12/(zeta_max-zeta12)),encode_bounded(p, 1.0), encode_bounded(n, n_max), encode_bounded(ka, ka_max), encode_bounded(kb-kb_min, kb_max-kb_min),  encode_bounded(hA, hA_max), encode_bounded(hB, hB_max), encode_bounded(I0, I0_max), encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		double eval_zeta12=0;
		if(prms[1]>0){
			eval_zeta12 = zeta_max*1/(1+std::exp(-prms[1]));
		}else{
			eval_zeta12 = zeta_max*std::exp(prms[1])/(1+std::exp(prms[1]));
		}

		SIdata SI = generateSIdata(tau, rho,
			eval_beta0, epsilon, gamma, eval_zeta12, 0.0,
			decode_bounded(prms[2], 1.0), decode_bounded(prms[3], n_max), decode_bounded(prms[4], ka_max), kb_min + decode_bounded(prms[5], kb_max-kb_min),
			decode_bounded(prms[6], hA_max),decode_bounded(prms[7], hB_max), 0.0, decode_bounded(prms[8], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[9], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	double ans_zeta12=0;
	if(min_itr->v[1]>0){
		ans_zeta12 = zeta_max*1/(1+std::exp(-min_itr->v[1]));
	}else{
		ans_zeta12 = zeta_max*std::exp(min_itr->v[1])/(1+std::exp(min_itr->v[1]));
	}

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = tau,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = 0.0,
			Rcpp::Named("p") =  decode_bounded(min_itr->v[2], 1.0),
			Rcpp::Named("n") = decode_bounded(min_itr->v[3], n_max),
			Rcpp::Named("ka") = decode_bounded(min_itr->v[4], ka_max),
			Rcpp::Named("kb") = kb_min + decode_bounded(min_itr->v[5], kb_max-kb_min),
			Rcpp::Named("hA") = decode_bounded(min_itr->v[6], hA_max),
			Rcpp::Named("hB") = decode_bounded(min_itr->v[7], hB_max),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = decode_bounded(min_itr->v[8], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[9], r_max)
		)
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_fullZ3( unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double zeta23, double p, double n, double ka, double kb, double hA, double hB, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;

	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), encode_bounded(zeta12+zeta23, zeta_max), std::log(zeta12)-std::log(zeta23), encode_bounded(p, 1.0), encode_bounded(n, n_max), encode_bounded(ka, ka_max), encode_bounded(kb-kb_min, kb_max-kb_min),  encode_bounded(hA, hA_max), encode_bounded(hB, hB_max), encode_bounded(I0, I0_max), encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		auto [eval_zeta12, eval_zeta23] = decode_zetas(prms[1], prms[2]);
		SIdata SI = generateSIdata(tau, rho,
			eval_beta0, epsilon, gamma, eval_zeta12, eval_zeta23,
			decode_bounded(prms[3], 1.0), decode_bounded(prms[4], n_max), decode_bounded(prms[5], ka_max), kb_min + decode_bounded(prms[6], kb_max-kb_min),
			decode_bounded(prms[7], hA_max),decode_bounded(prms[8], hB_max), 0.0, decode_bounded(prms[9], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[10], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	auto [ans_zeta12, ans_zeta23] = decode_zetas(min_itr->v[1], min_itr->v[2]);

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = tau,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = ans_zeta23,
			Rcpp::Named("p") =  decode_bounded(min_itr->v[3], 1.0),
			Rcpp::Named("n") = decode_bounded(min_itr->v[4], n_max),
			Rcpp::Named("ka") = decode_bounded(min_itr->v[5], ka_max),
			Rcpp::Named("kb") = kb_min + decode_bounded(min_itr->v[6], kb_max-kb_min),
			Rcpp::Named("hA") = decode_bounded(min_itr->v[7], hA_max),
			Rcpp::Named("hB") = decode_bounded(min_itr->v[8], hB_max),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = decode_bounded(min_itr->v[9], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[10], r_max)
		)
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_nbZ2(unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double hA, double hB, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;

	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), std::log(zeta12/(zeta_max-zeta12)), encode_bounded(hA, hA_max), encode_bounded(hB, hB_max), encode_bounded(I0, I0_max), encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		double eval_zeta12=0;
		if(prms[1]>0){
			eval_zeta12 = zeta_max*1/(1+std::exp(-prms[1]));
		}else{
			eval_zeta12 = zeta_max*std::exp(prms[1])/(1+std::exp(prms[1]));
		}
		SIdata SI = generateSIdata(0, rho,
			eval_beta0, epsilon, gamma, eval_zeta12, 0.0,
			0, 1, 0, 1,
			decode_bounded(prms[2], hA_max), decode_bounded(prms[3], hB_max), 0.0, decode_bounded(prms[4], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[5], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	double ans_zeta12=0;
	if(min_itr->v[1]>0){
		ans_zeta12 = zeta_max*1/(1+std::exp(-min_itr->v[1]));
	}else{
		ans_zeta12 = zeta_max*std::exp(min_itr->v[1])/(1+std::exp(min_itr->v[1]));
	}

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = 0.0,
			Rcpp::Named("p") = 0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("hA") = decode_bounded(min_itr->v[2], hA_max),
			Rcpp::Named("hB") = decode_bounded(min_itr->v[3], hB_max),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = decode_bounded(min_itr->v[4], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[5], r_max)
		)
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_nbZ3(unsigned int rho,
	double beta0, double epsilon, double gamma, double zeta12, double zeta23, double hA, double hB, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;

	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), encode_bounded(zeta12+zeta23, zeta_max), std::log(zeta12)-std::log(zeta23), encode_bounded(hA, hA_max), encode_bounded(hB, hB_max), encode_bounded(I0, I0_max),encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		auto [eval_zeta12, eval_zeta23] = decode_zetas(prms[1], prms[2]);
		SIdata SI = generateSIdata(0, rho,
			eval_beta0, epsilon, gamma, eval_zeta12, eval_zeta23,
			0, 1, 0, 1,
			decode_bounded(prms[3], hA_max), decode_bounded(prms[4], hB_max), 0.0, decode_bounded(prms[5], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[6], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	auto [ans_zeta12, ans_zeta23] = decode_zetas(min_itr->v[1], min_itr->v[2]);

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = ans_zeta23,
			Rcpp::Named("p") = 0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("hA") = decode_bounded(min_itr->v[3], hA_max),
			Rcpp::Named("hB") = decode_bounded(min_itr->v[4], hB_max),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = decode_bounded(min_itr->v[5], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[6], r_max)
		)
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_gmZ2(
	double beta0, double epsilon, double gamma,  double zeta12, double ga, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;

	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), std::log(zeta12/(zeta_max-zeta12)), std::log(ga), encode_bounded(I0, I0_max),encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		double eval_zeta12=0;
		if(prms[1]>0){
			eval_zeta12 = zeta_max*1/(1+std::exp(-prms[1]));
		}else{
			eval_zeta12 = zeta_max*std::exp(prms[1])/(1+std::exp(prms[1]));
		}
		
		SIdata SI = generateSIdata(0, 0,
            eval_beta0, epsilon, gamma,eval_zeta12, 0.0,
			0, 1, 0, 1,
			std::numeric_limits<double>::infinity(), 0, std::exp(prms[2]), decode_bounded(prms[3], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[4], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	double ans_zeta12=0;
	if(min_itr->v[1]>0){
		ans_zeta12 = zeta_max*1/(1+std::exp(-min_itr->v[1]));
	}else{
		ans_zeta12 = zeta_max*std::exp(min_itr->v[1])/(1+std::exp(min_itr->v[1]));
	}
	
	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = 0,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = 0.0,
			Rcpp::Named("p") =  0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("hA") = std::numeric_limits<double>::infinity(),
			Rcpp::Named("hB") = 0.0,
			Rcpp::Named("ga") = std::exp(min_itr->v[2]),
			Rcpp::Named("I0") = decode_bounded(min_itr->v[3], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[4], r_max)
		)
	);
}

// [[Rcpp::export]]
Rcpp::List lambdaSIR_Ox6_optim_gmZ3(
	double beta0, double epsilon, double gamma,  double zeta12, double zeta23, double ga, double I0, double r,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector OxfordSI_H2, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	using namespace lambdaSIR::Ox6;

	std::vector<double> prm = {std::log(beta0/(beta0_max-beta0)), encode_bounded(zeta12+zeta23, zeta_max), std::log(zeta12)-std::log(zeta23), std::log(ga), encode_bounded(I0, I0_max),encode_bounded(r, r_max)};

	auto eval = [&](const std::vector<double>& prms){
		double eval_beta0=0;
		if(prms[0]>0){
			eval_beta0 = beta0_max*1/(1+std::exp(-prms[0]));
		}else{
			eval_beta0 = beta0_max*std::exp(prms[0])/(1+std::exp(prms[0]));
		}
		auto [eval_zeta12, eval_zeta23] = decode_zetas(prms[1], prms[2]);
		SIdata SI = generateSIdata(0, 0,
            eval_beta0, epsilon, gamma,eval_zeta12,eval_zeta23,
			0, 1, 0, 1,
			std::numeric_limits<double>::infinity(), 0, std::exp(prms[3]), decode_bounded(prms[4], I0_max),
			OxfordSI,OxfordSI_H2,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		using evaluator = negative_binomial1_nloglk;
		evaluator Evaluator(decode_bounded(prms[5], r_max));
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	double ans_beta0=0;
	if(min_itr->v[0]>0){
		ans_beta0 = beta0_max*1/(1+std::exp(-min_itr->v[0]));
	}else{
		ans_beta0 = beta0_max*std::exp(min_itr->v[0])/(1+std::exp(min_itr->v[0]));
	}
	auto [ans_zeta12, ans_zeta23] = decode_zetas(min_itr->v[1], min_itr->v[2]);
	
	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = 0,
			Rcpp::Named("beta0") = ans_beta0,
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("zeta12") = ans_zeta12,
			Rcpp::Named("zeta23") = ans_zeta23,
			Rcpp::Named("p") =  0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("hA") = std::numeric_limits<double>::infinity(),
			Rcpp::Named("hB") = 0.0,
			Rcpp::Named("ga") = std::exp(min_itr->v[3]),
			Rcpp::Named("I0") = decode_bounded(min_itr->v[4], I0_max),
			Rcpp::Named("r") = decode_bounded(min_itr->v[5], r_max)
		)
	);
}
