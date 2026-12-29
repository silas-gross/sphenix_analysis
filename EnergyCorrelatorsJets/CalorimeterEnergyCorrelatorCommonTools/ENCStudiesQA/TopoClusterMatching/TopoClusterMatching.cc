#include "TopoClusterMatching.h"

TopoClusterMatching::TopoClusterMatching(const float mpT, const std::string& fn, const std::string& name):
	SubsysReco(name),
	minpt (mpT),
	fname (fn)
{
	getBins();
	h_ClusterN= new TH1F(
		       "h_ClusterN", "Real Clusters; Clusters; Events", 
	       		100, 0.9, 100.9);
	h_ClusterAll=new TH1F(
		       "h_ClusterAll", "All Clusters; Clusters; Events", 
	       		100, 0.9, 100.9);

	h_ClusterPCT=new TH1F(
		       "h_ClusterPCT", "Real Clusters; Real / All ; Events", 
	       		100, 0.01, 1);
	h_TruthN= new TH1F(
		       "h_TruthN", "Truth Particles; Truth Particles; Events", 
	       		1000, 0.9, 1000.9);
	h_TruthAll=new TH1F(
		       "h_TruthAll", "All Truth Particles; Truth Particles; Events", 
	       		1000, 0.9, 1000.9);

	h_TruthPCT=new TH1F(
		       "h_TruthPCT", "Matched Truth; Matched / All ; Events", 
	       		100, 0.01, 1);
	h_AllTruth=new TH1F(
			"h_AllTruth", "All Truth E_{T}; E_{T} [GeV]; N_{truth}",
			1000, minpt*0.9, 25);

	h_MatchedTruth=new TH1F(
			"h_MatchedTruth", "Matched Truth E_{T}; E_{T} [GeV]; N_{truth}",
			1000, minpt*0.9, 25);
	h_RealCluster=new TH1F(
			"h_RealCluster", "Real Cluster E_{T}; E_{T} [GeV]; N_{cluster}",
			1000, minpt*0.9, 25);
	h_AllCluster=new TH1F(
			"h_AllCluster", "All Cluster E_{T}; E_{T} [GeV]; N_{cluster}",
			1000, minpt*0.9, 25);
	h_ClusterPairETAll=new TH1F(
			"h_ClusterPairETAll", "Cluster Pair E_{T}; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}",
			clusterPTBin.size()-1, clusterPTBin.data());
	h_TruthPairETAll=new TH1F(
			"h_TruthPairETAll", "Truth Pair E_{T}; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}",
			clusterPTBin.size()-1, clusterPTBin.data());
	for(int i=0; i<(int)sub_bucket.size()-1; i++)
	{
		for(int j=0; j<(int)sub_bucket.at(i).size()-1; j++)
		{
			h_ClusterETAll_Div[i][j]=new TH1F(
					std::format("h_ClETAll_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Cluster E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T}; N_{cluster}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					1000, minpt*0.9, 25);
			
			h_ClusterPairETAll_Div[i][j]=new TH1F(
					std::format("h_ClPairETAll_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Cluster Pair E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					clusterPTBin.size()-1, clusterPTBin.data());
			
			h_TruthETAll_Div[i][j]=new TH1F(
					std::format("h_TrETAll_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Truth E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T}; N_{truth}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					1000, minpt*0.9, 25);
			
			h_TruthPairETAll_Div[i][j]=new TH1F(
					std::format("h_TrPairETAll_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Truth Pair E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					clusterPTBin.size()-1, clusterPTBin.data());
		}
	}
	h_ClusterPairET=new TH1F(
			"h_ClusterPairET", "Cluster Pair E_{T}; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}",
			clusterPTBin.size()-1, clusterPTBin.data());
	h_TruthPairET=new TH1F(
			"h_TruthPairET", "Truth Pair E_{T}; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}",
			clusterPTBin.size()-1, clusterPTBin.data());
	for(int i=0; i<(int)sub_bucket.size()-1; i++)
	{
		for(int j=0; j<(int)sub_bucket.at(i).size()-1; j++)
		{
			h_ClusterET_Div[i][j]=new TH1F(
					std::format("h_ClET_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Cluster E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T}; N_{cluster}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					1000, minpt*0.9, 25);
			
			h_ClusterPairET_Div[i][j]=new TH1F(
					std::format("h_ClPairET_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Cluster Pair E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					clusterPTBin.size()-1, clusterPTBin.data());
			
			h_TruthET_Div[i][j]=new TH1F(
					std::format("h_TrET_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Truth E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T}; N_{truth}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					1000, minpt*0.9, 25);
			
			h_TruthPairET_Div[i][j]=new TH1F(
					std::format("h_TrPairET_{}_{}", (int)lead_bucket[i], (int)sub_bucket[i][j]).c_str(),
					Form("Truth Pair E_{T}, %d< p_{T, lead}^{jet} < %d, %d< p_{T, sub}^{jet}<%d; E_{T, i} #times E_{T,j} / < E_{T, dijet} >^{2}; N_{pair}", (int)lead_bucket[i], (int)lead_bucket[i+1], (int)sub_bucket[i][j], (int)sub_bucket[i][j+1]),
					clusterPTBin.size()-1, clusterPTBin.data());
		}
	}
	h_TruthToClusterPt = new TH2F("h_TruthClusterPT", "Cluster pT; E_{T, cluster} [GeV]; N_{truth per cluster}; N_{cluster}", 
			/*clusterPTBin.size()-1, clusterPTBin.data(),*/ 1000, minpt*0.9, 25, 100, 0, 100);

	h_TruthToCluster = new TH1F("h_truthCluster", "Cluster-Truth; N_{truth per cluster}; N_{cluster}", 100, 0, 100);
	getGeometricHists();	
	event_cut = new DijetEventCuts(); //require a leading jet of 12 GeV sublead 7 GeV, keep it in |eta|<0.7, set dPhi > 3 pi/4
	
}
void TopoClusterMatching::getGeometricBins(std::array<std::vector<float>, 3>* Bins)
{
	std::vector<float> dPhiBins 	{};
	std::vector<float> dEtaBins 	{};
	std::vector<float> dRBins	{};
//Phi, eta bins are linear

	int n_bins = 100;
	float d_min	= 0.05;
	float dR_max	= 3.9; // just over to dPhi = pi, dEta = 2.2 
	float dEta_max	= 2.2; 
	float dPhi_max	= 1.2*M_PI;

	dPhiBins.push_back(5e-2);
	dEtaBins.push_back(5e-2);
	dRBins.push_back(5e-2);
	
	dPhiBins.push_back(d_min);
	dEtaBins.push_back(d_min);
	dRBins.push_back(d_min);

	float R_width	= std::abs(std::log10(dR_max)-std::log10(d_min))/(float)n_bins;
	float Eta_width	= std::abs(std::log10(dEta_max)-std::log10(d_min))/(float)n_bins;
	float Phi_width	= std::abs(std::log10(dPhi_max)-std::log10(d_min))/(float)n_bins;

	for( int i=1; i<n_bins; i++)
	{
	
		float dPBin = std::log10(dPhiBins.back()) + Phi_width;
		dPhiBins.push_back(std::pow(10, dPBin));
		
		float dEBin = std::log10(dEtaBins.back()) + Eta_width;
	        dEtaBins.push_back(std::pow(10, dEBin));
		
		float dRBin = std::log10(dRBins.back()) + R_width;
		dRBins.push_back(std::pow(10, dRBin));

	}
	Bins->at(0) = dPhiBins;
	Bins->at(1) = dEtaBins;
	Bins->at(2) = dRBins;
	return;	
}
void TopoClusterMatching::getGeometricHists()
{

	std::array<std::vector<float>, 3> geomBins {};
	getGeometricBins(&geomBins);
	MatchedTruth 	= new GeomHists("Matched Truth", geomBins, lead_bucket, sub_bucket ) ;
	AllTruth 	= new GeomHists("All Truth", geomBins, lead_bucket, sub_bucket ) ;
	RealCluster 	= new GeomHists("Real Clusters", geomBins, lead_bucket, sub_bucket) ;
	AllCluster	= new GeomHists("All Clusters", geomBins, lead_bucket, sub_bucket) ;
		
}
void TopoClusterMatching::getBins()
{
	//building the logarithmic bins 
	int nbins 	= 100;
	float min 	= 4e-5;//std::pow(minpt/30., 2); //use 30 GeV as Q approximation for this purpose
	float max 	= 0.95;
       	float binwidth 	= std::abs(std::log10(max) - std::log10(min));	
	binwidth	= binwidth/(float)nbins; //linear spacing in log
	clusterPTBin.push_back(1e-6);
	clusterPTBin.push_back(min);
	for(int i=1; i<nbins; i++)
	{
		float logbinlow	= std::log10(clusterPTBin.back());
		logbinlow 	= logbinlow + binwidth;
		
		clusterPTBin.push_back(std::pow(10, logbinlow));
	}
	clusterPTBin.push_back(1.);
	//for(int i=0; i<(int)clusterPTBin.size(); i++) std::cout<<"Bin: " <<i <<", lower bound: " <<clusterPTBin[i]<<std::endl;
	//create the buckets for which subleading and leading jets we have 
	int nbuckets 	= 6; 
	float minLJet	= 12.;
	float minSLRat	= 7./minLJet;
	float maxJet	= 100.;
//	float maxsubJet = 80;
	float bucketW	= (maxJet - minLJet)/((float)nbuckets);
	
	for(int i=0; i<nbuckets; i++)
	{
		float jetbucket = minLJet + bucketW*i;
		lead_bucket.push_back(jetbucket);
		std::vector<float> tempbins;
		//The subbuckets start at minSLRat and go to minLJet + bucket W*i+1
		//just use fixed number of buckets
//		float subw = (maxsubJet-minSLRat*minLJet)/5.; //2*(jetbucket+bucketW - jetbucket*minSLRat)/(float)nbuckets;
		for(int j=0; j<nbuckets; j++)
		{
			if(j==0) tempbins.push_back(minSLRat * minLJet);
			else tempbins.push_back(minLJet+bucketW*j); //keep the same bucketing with a wide one to capture the lowest range
			//tempbins.push_back( jetbucket*minSLRat + subw * j);
		}
		sub_bucket.push_back(tempbins);
	}
			
	return;

}

float TopoClusterMatching::getR(CandidateObj* o1, CandidateObj* o2)
{
	float deta = o1->eta - o2->eta;
	float dphi = std::abs(o1->phi - o2->phi);
	while (dphi > M_PI) dphi += - 2*M_PI; 
	dphi= std::abs(dphi);
	float R2 = std::pow(dphi,2) + std::pow(deta, 2);
	return std::sqrt(R2);
}

bool TopoClusterMatching::runDijetCut(PHCompositeNode* topNode)
{
	auto jets 	= findNode::getClass<JetContainer>(topNode, jet_node_name);
	bool isGood 	= event_cut->passesTheCut(jets);	
	return isGood;
}
std::pair<int, int> TopoClusterMatching::findBucket(float lpt, float slpt)
{
	//this just figures out which bin of the lead-sublead pt matrix to fill in 
	int l_i = 0; 
	int s_i	= 0;
	 
	for(int i = 0; i<(int)lead_bucket.size(); i++)
		if ( lpt < lead_bucket.at(i)){
		       	l_i = i-1;
			break;
		}
	for(int i = 0; i<(int)sub_bucket.at(l_i).size(); i++)
		if ( slpt < sub_bucket.at(l_i).at(i))
		{
			s_i = i-1;
			break;
		}
	//catch the overflow
	if(l_i == 0 && lpt > lead_bucket.at(2)) l_i = lead_bucket.size()-1;
	if(s_i == 0 && slpt > sub_bucket.at(0).at(2)) s_i = sub_bucket.at(0).size()-1;
	return std::make_pair(l_i, s_i);
}
bool TopoClusterMatching::isAMatch(CandidateObj* t, CandidateObj* c)
{
	bool matched = false;
	float erat = t->E / c->E;
	float dR = getR(t, c);
	if(erat > eratmin && dR < dRmax) matched = true;
	if(!t->isMatch) t->isMatch = matched;
	if(!c->isMatch) c->isMatch = matched;
	return matched;
}
void TopoClusterMatching::MatchAllTruthToClusters(PHCompositeNode* topNode) 
{
	auto truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
	std::vector<CandidateObj*> valid_truth {};
	if(!truthinfo) return;
	for(
		auto iter = truthinfo->GetSPHENIXPrimaryParticleRange().first; 
		iter != truthinfo->GetSPHENIXPrimaryParticleRange().second; 
		++iter
	   )
	{
//		if(!iter) continue;
		PHG4Particle* p = iter->second;
		if(!p) continue;
		bool goodKin = KinCuts(p);
		if(goodKin){
			CandidateObj* pt = new CandidateObj(p);
			if(pt->Et > minpt) valid_truth.push_back(pt);
			else continue;
			
			AllTruth->h_Phi->Fill(pt->phi);
			AllTruth->h_Eta->Fill(pt->eta);
			AllTruth->h_Phi_div[jet_bin_index.first][jet_bin_index.second]->Fill(pt->phi);	
			AllTruth->h_Eta_div[jet_bin_index.first][jet_bin_index.second]->Fill(pt->eta);	
			h_AllTruth->Fill(pt->Et);
			h_TruthETAll_Div[jet_bin_index.first][jet_bin_index.second]->Fill(pt->Et);
			
			continue;
		}
		else continue;
	}
	std::vector<CandidateObj*> valid_topo {};
	auto clusters = findNode::getClass<RawClusterContainer>(topNode, "TOPOCLUSTER_ALLCALO");
	if(!clusters)return;
	for(
		auto iter:clusters->getClustersMap()
	   )
	{
//		if(!iter) continue;
		bool goodKin = KinCuts(iter.second);
		if(goodKin)
		{
			CandidateObj* cl = new CandidateObj(iter.second);
			if(cl->Et > minpt) valid_topo.push_back(cl);
			else continue;
			AllCluster->h_Phi->Fill(cl->phi);
			AllCluster->h_Eta->Fill(cl->eta);
			AllCluster->h_Phi_div[jet_bin_index.first][jet_bin_index.second]->Fill(cl->phi);	
			AllCluster->h_Eta_div[jet_bin_index.first][jet_bin_index.second]->Fill(cl->eta);	

			h_AllCluster->Fill(cl->Et);
			h_ClusterETAll_Div[jet_bin_index.first][jet_bin_index.second]->Fill(cl->Et);
			continue;
		}
		else continue;
	}
	std::map<int, int> used_cluster_number {};
	std::vector<CandidateObj*> topo_real {};
	for(int i=0; i<(int)valid_truth.size(); i++)
	{
		CandidateObj* t = valid_truth[i];

		for(int j = 0; j<(int)valid_topo.size(); j++)
		{
			CandidateObj* c = valid_topo[j];
			bool matched = isAMatch(t, c);
			if(matched)
			{
				if( used_cluster_number.find(j) == used_cluster_number.end())
				{
					topo_real.push_back(c);
					used_cluster_number[j]=1;
					h_RealCluster->Fill(c->Et);
					h_ClusterET_Div[jet_bin_index.first][jet_bin_index.second]->Fill(c->Et);	
					h_MatchedTruth->Fill(t->Et);
					h_TruthET_Div[jet_bin_index.first][jet_bin_index.second]->Fill(t->Et);
					MatchedTruth->h_Phi->Fill(t->phi);
					MatchedTruth->h_Eta->Fill(t->eta);
					MatchedTruth->h_Phi_div[jet_bin_index.first][jet_bin_index.second]->Fill(t->phi);	
					MatchedTruth->h_Eta_div[jet_bin_index.first][jet_bin_index.second]->Fill(t->eta);	
					RealCluster->h_Phi->Fill(c->phi);
					RealCluster->h_Eta->Fill(c->eta);
					RealCluster->h_Phi_div[jet_bin_index.first][jet_bin_index.second]->Fill(c->phi);	
					RealCluster->h_Eta_div[jet_bin_index.first][jet_bin_index.second]->Fill(c->eta);	
				}
				else used_cluster_number[j]++;
				continue;
			}
			else continue;
		}
	}
//	std::cout<<"Percent of clusters that are real: " <<100*((float)topo_real.size()/(float)valid_topo.size())<<std::endl;
	for(auto t:used_cluster_number) h_TruthToCluster->Fill(t.second);
	for(auto t:used_cluster_number) h_TruthToClusterPt->Fill(valid_topo[t.first]->Et, t.second);
	h_ClusterN->Fill(topo_real.size());
	h_ClusterAll->Fill(valid_topo.size());
	h_ClusterPCT->Fill((float)topo_real.size()/(float)valid_topo.size());
	int tN = 0;
	for(int i = 0; i<(int)valid_truth.size(); i++) 
		if(valid_truth[i]->isMatch) tN++;
	h_TruthAll->Fill(valid_truth.size());
	h_TruthN->Fill(tN);
	h_TruthPCT->Fill((float)tN /(float)valid_truth.size());
	getEEC(valid_truth, true);
	getEEC(valid_topo, false);
	return;

}
void TopoClusterMatching::getEEC(std::vector<CandidateObj*> objs, bool isTruth)
{
	for(int i=0; i<(int)objs.size()-1; i++)
	{
	
//		if(objs.at(i)->isMatched == false) continue;
		for(int j=i+1; j<(int)objs.size(); j++)
		{
//			if(objs.at(j)->isMatched == false) continue;
			float pairEt = objs[i]->Et * objs[j]->Et;
			
			float deta = objs[i]->eta - objs[j]->eta;
		        
			float dphi = std::abs(objs[i]->phi - objs[j]->phi);
			while(dphi > M_PI) dphi += - 2*M_PI; 
			dphi= std::abs(dphi);
			
			float RL = getR(objs[i], objs[j]);

			if(isTruth){
				if(objs[i]->isMatch && objs[j]->isMatch){
			       		h_TruthPairET->Fill(pairEt/Q2);
					h_TruthPairET_Div[jet_bin_index.first][jet_bin_index.second]->Fill(pairEt/Q2);
					MatchedTruth->h_dPhi->Fill(dphi);
					MatchedTruth->h_dEta->Fill(deta);
					MatchedTruth->h_dR->Fill(RL);
					MatchedTruth->h_EEC->Fill(RL, pairEt/Q2);
					MatchedTruth->h_dPhi_div[jet_bin_index.first][jet_bin_index.second]->Fill(dphi);
					MatchedTruth->h_dEta_div[jet_bin_index.first][jet_bin_index.second]->Fill(deta);
					MatchedTruth->h_dR_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL);
					MatchedTruth->h_EEC_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL, pairEt/Q2);
				}
			       	h_TruthPairETAll->Fill(pairEt/Q2);
				h_TruthPairETAll_Div[jet_bin_index.first][jet_bin_index.second]->Fill(pairEt/Q2);
				AllTruth->h_dPhi->Fill(dphi);
				AllTruth->h_dEta->Fill(deta);
				AllTruth->h_dR->Fill(RL);
				AllTruth->h_EEC->Fill(RL, pairEt/Q2);
				AllTruth->h_dPhi_div[jet_bin_index.first][jet_bin_index.second]->Fill(dphi);
				AllTruth->h_dEta_div[jet_bin_index.first][jet_bin_index.second]->Fill(deta);
				AllTruth->h_dR_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL);
				AllTruth->h_EEC_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL, pairEt/Q2);
			}
			else
			{
				if(objs[i]->isMatch && objs[j]->isMatch){
					h_ClusterPairET->Fill(pairEt/Q2);
					h_ClusterPairET_Div[jet_bin_index.first][jet_bin_index.second]->Fill(pairEt/Q2);
					RealCluster->h_dPhi->Fill(dphi);
					RealCluster->h_dEta->Fill(deta);
					RealCluster->h_dR->Fill(RL);
					RealCluster->h_EEC->Fill(RL, pairEt/Q2);
					RealCluster->h_dPhi_div[jet_bin_index.first][jet_bin_index.second]->Fill(dphi);
					RealCluster->h_dEta_div[jet_bin_index.first][jet_bin_index.second]->Fill(deta);
					RealCluster->h_dR_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL);
					RealCluster->h_EEC_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL, pairEt/Q2);
				}
				h_ClusterPairETAll->Fill(pairEt/Q2);
				h_ClusterPairETAll_Div[jet_bin_index.first][jet_bin_index.second]->Fill(pairEt/Q2);
				AllCluster->h_dPhi->Fill(dphi);
				AllCluster->h_dEta->Fill(deta);
				AllCluster->h_dR->Fill(RL);
				AllCluster->h_EEC->Fill(RL, pairEt/Q2);
				AllCluster->h_dPhi_div[jet_bin_index.first][jet_bin_index.second]->Fill(dphi);
				AllCluster->h_dEta_div[jet_bin_index.first][jet_bin_index.second]->Fill(deta);
				AllCluster->h_dR_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL);
				AllCluster->h_EEC_div[jet_bin_index.first][jet_bin_index.second]->Fill(RL, pairEt/Q2);
		}
	}
}
return;
}
bool TopoClusterMatching::KinCuts(PHG4Particle* p)
{
	bool kingood {false};
	if(!p) return kingood;
	double pz {p->get_pz()};
	double e  {p->get_e()};
	double pt {std::sqrt(std::pow(p->get_px(),2) + std::pow(p->get_py(),2))};
	double eta { std::atanh(pz / e)}; 
	bool isEM {false};
	if( std::abs(eta) <= 1.1)
	{
		int pid = std::abs(p->get_pid());
		if( pid == 11 || pid == 13 || pid == 22) 
			isEM = true;
		else if( pid < 11 || pid > 16 ) 
			isEM = false;
		else return kingood;
		float threshold = isEM ? 0.2 : 0.5;
		if(e > threshold && pt > minpt ) kingood = true;
	}
	return kingood;
}
bool TopoClusterMatching::KinCuts(RawCluster* p)
{
	bool kingood {false};
	if(!p) return kingood;
	//float phi {p->get_phi()};
	float e	 {p->get_energy()};
	float r {p->get_r()};
	float z {p->get_z()};
	float eta = std::asinh(z/r);	
	if( std::abs(eta) <= 1.1)
		if(e/std::cosh(eta) > minpt) kingood = true;
	return kingood;
}
	 
int TopoClusterMatching::process_event(PHCompositeNode* topNode)
{
	//if(Verbosity > 1) 
	std::cout<<"event number: " <<n_evt<<std::endl;
	n_evt++;

	bool isDijet = runDijetCut(topNode);	
	if(!isDijet) return Fun4AllReturnCodes::EVENT_OK;

	jet_bin_index	= findBucket(event_cut->getLeadPt(), event_cut->getSubleadPt());
	if(jet_bin_index.first < 0 || jet_bin_index.second < 0 ) return Fun4AllReturnCodes::EVENT_OK; //no need to keep around 

	Q2 = 0.5* ( std::pow(event_cut->getLeadPt(), 2) + std::pow(event_cut->getSubleadPt(), 2));
	MatchAllTruthToClusters(topNode);	

	return Fun4AllReturnCodes::EVENT_OK;
}
int TopoClusterMatching::End([[maybe_unused]] PHCompositeNode* topNode)
{
	TFile* f = new TFile(fname.c_str(), "RECREATE");
	f->cd();
	h_AllTruth->Write();
	h_MatchedTruth->Write();
	h_RealCluster->Write();
	h_AllCluster->Write();

	h_TruthPairET->Write();
	h_ClusterPairET->Write();

	h_TruthPairETAll->Write();
	h_ClusterPairETAll->Write();
	
	h_TruthToCluster->Write();
	h_TruthToClusterPt->Write();

	h_ClusterN->Write();
	h_ClusterAll->Write();
	h_ClusterPCT->Write();
	
	h_TruthN->Write();
	h_TruthAll->Write();
	h_TruthPCT->Write();
	
	AllTruth->h_Eta->Write();	
	MatchedTruth->h_Eta->Write();	
	AllCluster->h_Eta->Write();	
	RealCluster->h_Eta->Write();	
	
	AllTruth->h_Phi->Write();	
	MatchedTruth->h_Phi->Write();	
	AllCluster->h_Phi->Write();	
	RealCluster->h_Phi->Write();	
	
	AllTruth->h_dPhi->Write();	
	MatchedTruth->h_dPhi->Write();	
	AllCluster->h_dPhi->Write();	
	RealCluster->h_dPhi->Write();	
	
	AllTruth->h_dR->Write();	
	MatchedTruth->h_dR->Write();	
	AllCluster->h_dR->Write();	
	RealCluster->h_dR->Write();	
	
	AllTruth->h_dEta->Write();	
	MatchedTruth->h_dEta->Write();	
	AllCluster->h_dEta->Write();	
	RealCluster->h_dEta->Write();	
	
	AllTruth->h_EEC->Write();	
	MatchedTruth->h_EEC->Write();	
	AllCluster->h_EEC->Write();	
	RealCluster->h_EEC->Write();	
	
	TDirectory* dir = f->mkdir("jet_dep");
	dir->cd(); 
	for(int i=0; i<(int)h_ClusterPairET_Div.size(); i++)
	{
		TDirectory* sd = dir->mkdir(std::format("lead_bin_{}", i).c_str());
		sd->cd();
	       	for(int j=0; j<(int)h_ClusterPairET_Div[i].size(); j++)
	       	{
			if(!h_ClusterPairET_Div[i][j] ) continue;
			if( h_ClusterPairET_Div[i][j]->GetEntries() > 0 ) h_ClusterPairET_Div[i][j]->Write();
			
			if( !h_ClusterPairETAll_Div[i][j] ) continue;
			if( h_ClusterPairETAll_Div[i][j]->GetEntries() > 0 ) h_ClusterPairETAll_Div[i][j]->Write();
			
			if(!h_TruthPairET_Div[i][j]) continue;
			if( h_TruthPairET_Div[i][j]->GetEntries() > 0 ) h_TruthPairET_Div[i][j]->Write();
			
			if(!h_TruthPairETAll_Div[i][j]) continue;
			if( h_TruthPairETAll_Div[i][j]->GetEntries() > 0 ) h_TruthPairETAll_Div[i][j]->Write();
			
			if(!h_ClusterET_Div[i][j] ) continue;
			if( h_ClusterET_Div[i][j]->GetEntries() > 0 ) h_ClusterET_Div[i][j]->Write();
			
			if( !h_ClusterETAll_Div[i][j] ) continue;
			if( h_ClusterETAll_Div[i][j]->GetEntries() > 0 ) h_ClusterETAll_Div[i][j]->Write();
			
			if(!h_TruthET_Div[i][j]) continue;
			if( h_TruthET_Div[i][j]->GetEntries() > 0 ) h_TruthET_Div[i][j]->Write();
			
			if(!h_TruthETAll_Div[i][j]) continue;
			if( h_TruthETAll_Div[i][j]->GetEntries() > 0 ) h_TruthETAll_Div[i][j]->Write();
			
			if(!AllTruth->h_Eta_div[i][j]) continue;	
			if( AllTruth->h_Eta_div[i][j]->GetEntries() > 0 ) AllTruth->h_Eta_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_Eta_div[i][j]) continue;	
			if( MatchedTruth->h_Eta_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_Eta_div[i][j]->Write(); 
			
			if(!AllCluster->h_Eta_div[i][j]) continue;	
			if( AllCluster->h_Eta_div[i][j]->GetEntries() > 0 ) AllCluster->h_Eta_div[i][j]->Write(); 
			
			if(!RealCluster->h_Eta_div[i][j]) continue;	
			if( RealCluster->h_Eta_div[i][j]->GetEntries() > 0 ) RealCluster->h_Eta_div[i][j]->Write(); 
			
			if(!AllTruth->h_Phi_div[i][j]) continue;	
			if( AllTruth->h_Phi_div[i][j]->GetEntries() > 0 ) AllTruth->h_Phi_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_Phi_div[i][j]) continue;	
			if( MatchedTruth->h_Phi_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_Phi_div[i][j]->Write(); 
			
			if(!AllCluster->h_Phi_div[i][j]) continue;	
			if( AllCluster->h_Phi_div[i][j]->GetEntries() > 0 ) AllCluster->h_Phi_div[i][j]->Write(); 
			
			if(!RealCluster->h_Phi_div[i][j]) continue;	
			if( RealCluster->h_Phi_div[i][j]->GetEntries() > 0 ) RealCluster->h_Phi_div[i][j]->Write(); 
			
			if(!AllTruth->h_dEta_div[i][j]) continue;	
			if( AllTruth->h_dEta_div[i][j]->GetEntries() > 0 ) AllTruth->h_dEta_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_dEta_div[i][j]) continue;	
			if( MatchedTruth->h_dEta_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_dEta_div[i][j]->Write(); 
			
			if(!AllCluster->h_dEta_div[i][j]) continue;	
			if( AllCluster->h_dEta_div[i][j]->GetEntries() > 0 ) AllCluster->h_dEta_div[i][j]->Write(); 
			
			if(!RealCluster->h_dEta_div[i][j]) continue;	
			if( RealCluster->h_dEta_div[i][j]->GetEntries() > 0 ) RealCluster->h_dEta_div[i][j]->Write(); 
			
			if(!AllTruth->h_dPhi_div[i][j]) continue;	
			if( AllTruth->h_dPhi_div[i][j]->GetEntries() > 0 ) AllTruth->h_Phi_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_dPhi_div[i][j]) continue;	
			if( MatchedTruth->h_dPhi_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_dPhi_div[i][j]->Write(); 
			
			if(!AllCluster->h_dPhi_div[i][j]) continue;	
			if( AllCluster->h_dPhi_div[i][j]->GetEntries() > 0 ) AllCluster->h_dPhi_div[i][j]->Write(); 
			
			if(!RealCluster->h_dPhi_div[i][j]) continue;	
			if( RealCluster->h_dPhi_div[i][j]->GetEntries() > 0 ) RealCluster->h_dPhi_div[i][j]->Write(); 
			
			if(!AllTruth->h_dR_div[i][j]) continue;	
			if( AllTruth->h_dR_div[i][j]->GetEntries() > 0 ) AllTruth->h_dR_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_dR_div[i][j]) continue;	
			if( MatchedTruth->h_dR_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_dR_div[i][j]->Write(); 
			
			if(!AllCluster->h_dR_div[i][j]) continue;	
			if( AllCluster->h_dR_div[i][j]->GetEntries() > 0 ) AllCluster->h_dR_div[i][j]->Write(); 
			
			if(!RealCluster->h_dR_div[i][j]) continue;	
			if( RealCluster->h_dR_div[i][j]->GetEntries() > 0 ) RealCluster->h_dR_div[i][j]->Write(); 
			
			if(!AllTruth->h_EEC_div[i][j]) continue;	
			if( AllTruth->h_EEC_div[i][j]->GetEntries() > 0 ) AllTruth->h_EEC_div[i][j]->Write(); 
			
			if(!MatchedTruth->h_EEC_div[i][j]) continue;	
			if( MatchedTruth->h_EEC_div[i][j]->GetEntries() > 0 ) MatchedTruth->h_EEC_div[i][j]->Write(); 
			
			if(!AllCluster->h_EEC_div[i][j]) continue;	
			if( AllCluster->h_EEC_div[i][j]->GetEntries() > 0 ) AllCluster->h_EEC_div[i][j]->Write(); 
			
			if(!RealCluster->h_EEC_div[i][j]) continue;	
			if( RealCluster->h_EEC_div[i][j]->GetEntries() > 0 ) RealCluster->h_EEC_div[i][j]->Write(); 
		}
	       	dir->cd();
	}	      
        f->cd();
	f->Write();	
	f->Close();
	return Fun4AllReturnCodes::EVENT_OK;
}

