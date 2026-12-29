// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef TOPOCLUSTERMATCHING_H
#define TOPOCLUSTERMATCHING_H

#include <fun4all/SubsysReco.h>
#include <fun4all/Fun4AllBase.h>
#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

//vertex stuff
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

//G4 objects

#include <g4main/PHG4Particle.h>
#include <g4main/PHG4Hit.h>
#include <g4main/PHG4TruthInfoContainer.h>


#include <phhepmc/PHHepMCGenEvent.h>  
#include <phhepmc/PHHepMCGenEventMap.h>
#include <HepMC/GenEvent.h>

//jetbase objects 

#include <jetbase/JetContainer.h>
#include <jetbase/JetContainerv1.h>
#include <jetbase/Jetv1.h>

//calo tower and cluster stuff 
//Calo towers 
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfoContainerv2.h>
#include <calobase/TowerInfov2.h>
#include <calobase/TowerInfov1.h>
#include <calobase/TowerInfo.h>
#include <calobase/RawTowerDefs.h>
#include <calobase/RawCluster.h>
#include <calobase/RawClusterUtility.h>
#include <calobase/RawTowerContainer.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/RawTowerGeomContainer_Cylinderv1.h>

#include "DijetEventCuts.h"

#include <string>
#include <math.h>
#include <vector>
#include <utility>
#include <format>
#include <array>
#include <algorithm>

//root
#include <TH1.h>
#include <TH2.h>
#include <TFile.h>
#include <TDirectory.h>

class PHCompositeNode;

class CandidateObj
{
 public:
	CandidateObj(PHG4Particle* truth) 
	{
		//puts a truth particle in this stripped down form
		E = truth->get_e();
		float px = truth->get_px();
		float py = truth->get_py();
		float pz = truth->get_pz();
		pt = std::sqrt(std::pow(px, 2) + std::pow(py, 2));
		phi = std::atan2(py, px);
		eta = std::atanh(pz / E);
		Et = E / std::cosh(eta);
	}
	CandidateObj(RawCluster* cl)
	{
		//puts a cluster in this stripped down form 
		E = cl->get_energy();
		phi = cl->get_phi();
		float r = cl->get_r();
		float z = cl->get_z();
		eta = std::asinh(z/r);
		Et = E / std::cosh(eta);
		pt = Et;
	}
	~CandidateObj(){};
	float E {-999.};
	float Et {-999};
	float pt {-999.};
	float phi {-999.};
	float eta {-999.};
	bool isMatch {false};

};
//Geometric hists
class GeomHists{
	
 public:
 	GeomHists(std::string n, std::array<std::vector<float>, 3> geom, std::vector<float> lead_bucket, std::vector<std::vector<float>> sub_bucket)
	{
		name = n;
		std::string conn_name = StripSpace(name);
		std::string isTruth = "Clusters";
		if(name.find("Truth") != std::string::npos) isTruth="Truth Particles";
		h_Eta = new TH1F(
				Form("h_Eta_%s", conn_name.c_str()),
				Form("%s #eta; #eta; N_{%s}", name.c_str(), isTruth.c_str()),
				26, -1.5, 1.5);

		h_Phi = new TH1F(
				Form("h_Phi_%s", conn_name.c_str()),
				Form("%s #varphi; #varphi; N_{%s}", name.c_str(), isTruth.c_str()),
				64, -M_PI, M_PI);
		h_dPhi = new TH1F(
				Form("h_dPhi_%s", conn_name.c_str()),
				Form("%s Pairs #Delta #varphi; #Delta #varphi; N_{pairs}", name.c_str()),
			geom.at(0).size()-1, geom.at(0).data());
			
		h_dEta = new TH1F(
				Form("h_dEta_%s", conn_name.c_str()),
				Form("%s Pairs #Delta #eta; #Delta #eta; N_{pairs}", name.c_str()),
			geom.at(1).size()-1, geom.at(1).data());

		h_dR = new TH1F(
				Form("h_dR_%s", conn_name.c_str()),
				Form("%s Pairs #Delta R; #Delta R; N_{pairs}", name.c_str()),
			geom.at(2).size()-1, geom.at(2).data());

		h_EEC = new TH1F(
				Form("h_EEC_%s", conn_name.c_str()),
				Form("%s EEC; #Delta R_{L}; EEC", name.c_str()),
			geom.at(2).size()-1, geom.at(2).data());
		for(int i=0; i<(int)sub_bucket.size()-1; i++)
		{
			for(int j=0; j<(int)sub_bucket.at(i).size()-1; j++)
			{
				h_Eta_div[i][j] = new TH1F(
						Form("h_Eta_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s #eta, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #eta; N_{%s}", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1], isTruth.c_str()),
						26, -1.5, 1.5);

				h_Phi_div[i][j] = new TH1F(
						Form("h_Phi_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s #varphi, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #varphi; N_{%s}", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1], isTruth.c_str()),
						64, -M_PI, M_PI);
				h_dPhi_div[i][j] = new TH1F(
						Form("h_dPhi_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s Pairs #Delta #varphi, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #Delta #varphi; N_{pairs}", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					geom.at(0).size()-1, geom.at(0).data());
					
				h_dEta_div[i][j] = new TH1F(
						Form("h_dEta_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s Pairs #Delta #eta, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #Delta #eta; N_{pairs}", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					geom.at(1).size()-1, geom.at(1).data());

				h_dR_div[i][j] = new TH1F(
						Form("h_dR_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s Pairs #Delta R, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #Delta R; N_{pairs}", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					geom.at(2).size()-1, geom.at(2).data());

				h_EEC_div[i][j] = new TH1F(
						Form("h_EEC_%s_%d_%d", conn_name.c_str(), (int)lead_bucket[i], (int)sub_bucket[i][j]),
						Form("%s EEC, %d>p_{T, lead}^{jet} < %d, %d < p_{T, sub}^{jet}<%d ; #Delta R_{L}; EEC", name.c_str(), (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					geom.at(2).size()-1, geom.at(2).data());
			}
		}

	}
		
	~GeomHists(){};

	std::string StripSpace(std::string words)
	{
		std::string outwords = words;
		std::replace( outwords.begin(), outwords.end(), ' ', '_');
		return outwords;
	}

	std::string name;
	
	TH1F* h_Eta	{nullptr};
	TH1F* h_Phi	{nullptr};
	TH1F* h_dEta	{nullptr};
	TH1F* h_dPhi	{nullptr};
	TH1F* h_dR	{nullptr};
	TH1F* h_EEC	{nullptr};

	std::array< std::array<TH1F*, 6>, 6> h_Eta_div	{}; 
	std::array< std::array<TH1F*, 6>, 6> h_Phi_div	{}; 
	std::array< std::array<TH1F*, 6>, 6> h_dEta_div	{}; 
	std::array< std::array<TH1F*, 6>, 6> h_dPhi_div	{}; 
	std::array< std::array<TH1F*, 6>, 6> h_dR_div	{}; 
	std::array< std::array<TH1F*, 6>, 6> h_EEC_div	{}; 

};

class TopoClusterMatching : public SubsysReco
{
 public:

  TopoClusterMatching(const float mpT=0.0, const std::string &fn = "text.root", const std::string &name = "TopoClusterMatching");

  ~TopoClusterMatching(){};

  /** Called during initialization.
      Typically this is where you can book histograms, and e.g.
      register them to Fun4AllServer (so they can be output to file
      using Fun4AllServer::dumpHistos() method).
   */
//  int Init(PHCompositeNode *topNode) override;

  /** Called for first event when run number is known.
      Typically this is where you may want to fetch data from
      database, because you know the run number. A place
      to book histograms which have to know the run number.
   */
  //int InitRun(PHCompositeNode *topNode) override;

  /** Called for each event.
      This is where you do the real work.
   */
  int process_event(PHCompositeNode *topNode) override;

  /// Clean up internals after each event.
 // int ResetEvent(PHCompositeNode *topNode) override;

  /// Called at the end of each run.
 // int EndRun(const int runnumber) override;

  /// Called at the end of all processing.
 int End([[maybe_unused]] PHCompositeNode *topNode) override;

  /// Reset
//  int Reset(PHCompositeNode * /*topNode*/) override;

  //void Print(const std::string &what = "ALL") const override;

 private:
  	int n_evt	{0};
	int n_good	{0};
	float minpt	{0.};
	float Q2	{-999.};
	float eratmin	{0.9};
	float dRmax	{0.35};
	
	std::string jet_node_name {"AntiKt_Truth_r04"};
	std::string fname {"text.root"};
	std::pair<int, int> jet_bin_index {0,0};
	void getBins	();
	void getGeometricBins	(std::array<std::vector<float>, 3>*);
	void getGeometricHists	();
	bool runDijetCut(PHCompositeNode*);
	bool isAMatch	(CandidateObj*, CandidateObj*);
	float getR 	(CandidateObj*, CandidateObj*);	
	void getEEC(std::vector<CandidateObj*>, bool );

	bool KinCuts(PHG4Particle* );
	bool KinCuts(RawCluster* );	
	void MatchAllTruthToClusters	(PHCompositeNode*);
	std::pair<int, int> findBucket	(float, float);
	
		
	std::vector<float> clusterPTBin {};
	std::vector<float> lead_bucket {};
	std::vector<std::vector<float>> sub_bucket {};	

	DijetEventCuts* event_cut {nullptr};
	
	TH1F* h_ClusterPairET {nullptr};
	TH1F* h_TruthPairET {nullptr};
	
	std::array< std::array<TH1F*, 6>, 6> h_ClusterPairET_Div{};  
	std::array< std::array<TH1F*, 6>, 6> h_TruthPairET_Div{};  
	
	std::array< std::array<TH1F*, 6>, 6> h_ClusterET_Div{};  
	std::array< std::array<TH1F*, 6>, 6> h_TruthET_Div{};  
	
	TH1F* h_ClusterPairETAll {nullptr};
	TH1F* h_TruthPairETAll {nullptr};
	
	std::array< std::array<TH1F*,6>, 6> h_ClusterPairETAll_Div{};  
	std::array< std::array<TH1F*, 6>, 6> h_TruthPairETAll_Div{};  
	
	std::array< std::array<TH1F*, 6>, 6> h_ClusterETAll_Div{};  
	std::array< std::array<TH1F*, 6>, 6> h_TruthETAll_Div{};  
	
	TH1F* h_MatchedTruth {nullptr};
	TH1F* h_AllTruth {nullptr};
	TH1F* h_RealCluster {nullptr};
	TH1F* h_AllCluster {nullptr};

	TH1F* h_TruthToCluster {nullptr};
	TH2F* h_TruthToClusterPt {nullptr};
	
	TH1F* h_ClusterN {nullptr};
	TH1F* h_ClusterAll {nullptr};
	TH1F* h_ClusterPCT {nullptr};

	TH1F* h_TruthN {nullptr};
	TH1F* h_TruthAll {nullptr};
	TH1F* h_TruthPCT {nullptr};
	
	GeomHists* MatchedTruth {nullptr};
	GeomHists* AllTruth	{nullptr};
	GeomHists* RealCluster	{nullptr};
	GeomHists* AllCluster	{nullptr};
	
};

#endif // TOPOCLUSTERMATCHING_H
