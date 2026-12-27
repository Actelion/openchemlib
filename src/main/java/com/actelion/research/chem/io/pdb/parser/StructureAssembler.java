package com.actelion.research.chem.io.pdb.parser;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.HydrogenAssembler;
import com.actelion.research.chem.conf.VDWRadii;
import com.actelion.research.chem.interactions.statistics.WaterInteractionHelper;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;
import com.actelion.research.chem.io.pdb.calc.BondsCalculator;
import com.actelion.research.util.IntArrayComparator;
import com.actelion.research.util.SortedList;

import java.util.*;

/**
 * @author JW,TLS
 * 2019-2025
 * The StructureAssembler class takes a list of AtomRecords and constructs the 3D-Molecules. Protein atoms are grouped 
 * together, HETATM records are grouped according to their connectivity into non-bonded fragments.
 * HETATM molecules that are connected to the protein are merged with it unless detachCovalentLigands==true.
 */

public class StructureAssembler {
	public static final String PROTEIN_GROUP = "protein";
	public static final String SOLVENT_GROUP = "water";
	public static final String LIGAND_GROUP = "ligand";

	// Numbers taken from DOI 10.1038/s41598-023-43659-w; Mark Kriegel & Yves A. Muller; 2023
	// De novo prediction of explicit water molecule positions by a novel algorithm within the protein design software MUMBO
	private static final double MIN_PROTEIN_NEIGHBOR_COUNT_FOR_HAPPY_WATER = 2;

	private final SortedList<int[]> mTemplateConnectionList,mNonStandardConnectionList;
	private final List<AtomRecord> mAtomList;
	private TreeSet<String> mCovalentLigandGroupSet;
	private final boolean mDetachCovalentLigands,mAssignHappyWaterToProtein;
	private Map<String,List<Molecule3D>> mTypeNameToMoleculeListMap;
	private final Map<Integer,AtomRecord> mSerial2AtomRecordMap;
	private final Map<Integer,AtomRecord[]> mSerial2WaterNeighborMap;
	private final Map<String,String> mGroupToReassignedGroupMap;

	/**
	 * Creates a new StructureAssembler ready to create molecules from the given protein- and het-atoms.
	 * @param templateConnections sorted bond atom list of disulfide bonds and non-standard-group bonds plus all or some het-atom bonds
	 * @param nonStandardConnections whether connections include all het-atom bonds (pdb-file) or just some (mmcif-file)
	 * @param atomRecords
	 * @param detachCovalentLigands	whether covalent ligands shall be detached as ligands or be part of the protein
	 */
	public StructureAssembler(SortedList<int[]> templateConnections, SortedList<int[]> nonStandardConnections,
							  List<AtomRecord> atomRecords, boolean detachCovalentLigands, boolean assignHappyWaterToProtein) {
		mTemplateConnectionList = templateConnections;
		mNonStandardConnectionList = nonStandardConnections == null ? new SortedList<>(new IntArrayComparator()) : nonStandardConnections;
		mAtomList = atomRecords;
		mDetachCovalentLigands = detachCovalentLigands;
		mAssignHappyWaterToProtein = assignHappyWaterToProtein;
		mGroupToReassignedGroupMap = new TreeMap<>();
		mSerial2AtomRecordMap = new TreeMap<>();
		for (AtomRecord atom : atomRecords)
			mSerial2AtomRecordMap.put(atom.getSerialId(), atom);
		mSerial2WaterNeighborMap = new TreeMap<>();
	}

	/**
	 * Does the work to build molecules from given protein- and het-atoms.
	 * @return
	 */
	public Map<String,List<Molecule3D>> assemble() {
		if (!mDetachCovalentLigands)
			return assembleMolecules();

		// Bridge markers are needed only while building the detached residues.
		AtomRecord[] previous = new AtomRecord[mAtomList.size()];
		int index = 0;
		for (AtomRecord atom : mAtomList)
			previous[index++] = atom.getCovalentBridgeAtom();

		try {
			return assembleMolecules();
		} finally {
			index = 0;
			for (AtomRecord atom : mAtomList)
				atom.setCovalentBridgeAtom(previous[index++]);
		}
	}

	private Map<String,List<Molecule3D>> assembleMolecules() {
		detectMetalLigandAndDisulfideBonds();

		// Assign atom groups to other groups if we have custom or template bonds connecting them.
		mergeAtomGroupsByBonds();

		if (mAssignHappyWaterToProtein)
			mergeHappyWaterWithProtein();

		mTypeNameToMoleculeListMap = new HashMap<>();
		mTypeNameToMoleculeListMap.putIfAbsent(SOLVENT_GROUP, new ArrayList<>());
		mTypeNameToMoleculeListMap.putIfAbsent(LIGAND_GROUP, new ArrayList<>());

		TreeMap<String,Residue> proteinResidueMap = new TreeMap<>();
		TreeMap<String,Residue> hetAtomResidueMap = new TreeMap<>();
		for (AtomRecord atom : mAtomList) {
			String residueKey = getAssignedGroup(atom);
			if (PROTEIN_GROUP.equals(residueKey)) {
				String residueName = atom.getGroupName();
				Residue residue = proteinResidueMap.get(residueName);
				if (residue == null)
					proteinResidueMap.put(residueName, new Residue(true, true, false, atom));
				else
					residue.addAtom(atom);
			}
			else {
				Residue residue = hetAtomResidueMap.get(residueKey);
				if (residue == null)
					hetAtomResidueMap.put(residueKey, new Residue(false, false, false, atom));
				else
					residue.addAtom(atom);
			}
		}
		for (Residue residue : proteinResidueMap.values())
			residue.build();
		for (Residue residue : hetAtomResidueMap.values())
			residue.build();

		// Build protein from atom records and amino acid templates with correct bond orders.
		// For unusual amino acids, where no template exists, PDB/MMCIF files should contain CONECT records for them.
		// If these exist, bonds are created from them, otherwise bonds are created from geometry.
		// Then, bond orders are calculated from geometry and the protein is added to the mTypeNameToMoleculeListMap.
		if (!proteinResidueMap.isEmpty())
			buildProtein(proteinResidueMap);

		// Ligands and solvents are created from HetAtoms and CONECT records, which result in single bonds
		// unless one of the atoms is a metal atoms, when a zero-oder bond is formed.
		// Then, proper bond orders are calculated from geometry.
		buildHetResidues(hetAtomResidueMap);

		return mTypeNameToMoleculeListMap;
	}

	private void detectMetalLigandAndDisulfideBonds() {
		ArrayList<AtomRecord> metalAtoms = new ArrayList<>();
		ArrayList<AtomRecord> heteroAtoms = new ArrayList<>();
		ArrayList<AtomRecord> sulfurAtoms = new ArrayList<>();
		ArrayList<AtomRecord> waterAtoms = mAssignHappyWaterToProtein ? new ArrayList<>() : null;

		for (AtomRecord atom : mAtomList) {
			if (Molecule.isAtomicNoMetal(atom.getAtomicNo()))
				metalAtoms.add(atom);
			else if (Molecule.isAtomicNoElectronegative(atom.getAtomicNo()))
				heteroAtoms.add(atom);
			if (atom.getAtomicNo() == 16)
				sulfurAtoms.add(atom);
			if (mAssignHappyWaterToProtein && atom.getAtomicNo() == 8 && atom.getResName().startsWith("HOH"))
				waterAtoms.add(atom);
		}

		for (AtomRecord metal : metalAtoms) {
			for (AtomRecord hetero : heteroAtoms) {
				double limit = 0.5 * VDWRadii.getVDWRadius(metal.getAtomicNo()) + VDWRadii.getVDWRadius(hetero.getAtomicNo());
				addConnectionIfDistanceSmallerThan(metal, hetero, limit);
			}
		}
		for (int i=1; i<sulfurAtoms.size(); i++)
			if (!sulfurAtoms.get(i).isHetAtom())
				for (int j=0; j<i; j++)
					if (!sulfurAtoms.get(j).isHetAtom())
						addConnectionIfDistanceSmallerThan(sulfurAtoms.get(j), sulfurAtoms.get(i), 3.0);

		if (mAssignHappyWaterToProtein) {
			ArrayList<AtomRecord> proteinAndWaterNeighbors = new ArrayList<>();
			for (AtomRecord water : waterAtoms) {
				proteinAndWaterNeighbors.clear();
				for (AtomRecord hetero : heteroAtoms) {
					double distance = water.getAtomCoordinates().distance(hetero.getAtomCoordinates());
					if (WaterInteractionHelper.qualifiesAsWaterNeighbour(hetero.getAtomicNo(), distance)) {
						if ((hetero.getAtomicNo() == 8 && hetero.getResName().startsWith("HOH"))
						 || PROTEIN_GROUP.equals(getAssignedGroup(hetero)))
							proteinAndWaterNeighbors.add(hetero);
					}
				}
				mSerial2WaterNeighborMap.put(water.getSerialId(), proteinAndWaterNeighbors.toArray(new AtomRecord[0]));
			}
		}
	}

	private void addConnectionIfDistanceSmallerThan(AtomRecord atom1, AtomRecord atom2, double distance) {
		double dx = Math.abs(atom1.getX() - atom2.getX());
		if (dx < distance) {
			double dy = Math.abs(atom1.getY() - atom2.getY());
			if (dy < distance) {
				double dz = Math.abs(atom1.getZ() - atom2.getZ());
				if (dz < distance) {
					if (dx*dx+dy*dy+dz*dz < distance*distance) {
						int[] connection = new int[2];
						connection[0] = atom1.getSerialId();
						connection[1] = atom2.getSerialId();
						Arrays.sort(connection);
						mNonStandardConnectionList.add(connection);
					}
				}
			}
		}
	}

	private void buildProtein(TreeMap<String,Residue> proteinResidueMap) {
		Residue[] residues = proteinResidueMap.values().toArray(new Residue[0]);
		Arrays.sort(residues, (c1,c2) -> {
			int comparison = c1.getChainID().compareTo(c2.getChainID());
			if (comparison != 0) //different chains
				return comparison;
			comparison = Integer.compare(c1.getResnum(), c2.getResnum());
			if (comparison != 0)
				return comparison;
			return c1.getInsertionCode().compareTo(c2.getInsertionCode());
		} );

		ProteinSynthesizer proteinSynthesizer = new ProteinSynthesizer();
		List<Molecule3D> protMols = new ArrayList<>();
		for (Residue residue : residues) {
			Molecule3D fragment = residue.getMolecule();
// seems not necessary; TLS Jul-2026
//			if(fragment.getAtomAmino(0).trim().equals("ACT") || fragment.getAtomAmino(0).trim().equals("LIG")) {
//System.out.println("$$$ WARNING: LIG/ACT in Protein Residues");
//				mTypeNameToMoleculeListMap.get(LIGAND_GROUP).add(fragment);
//				continue;
//			}
//			else if(fragment.getAtomAmino(0).trim().equals("HOH")) {
//System.out.println("$$$ WARNING: Water in Protein Residues");
//				mTypeNameToMoleculeListMap.get(SOLVENT_GROUP).add(fragment);
//				continue;
//			}

			if(proteinSynthesizer.addResidue(fragment)) {
				if(residue.isTerminal()) {
					protMols.add(proteinSynthesizer.getProtein());
					proteinSynthesizer = new ProteinSynthesizer();
				}
			}
			else { //coupling failed
				protMols.add(proteinSynthesizer.getProtein());
				proteinSynthesizer = new ProteinSynthesizer();
				proteinSynthesizer.addResidue(fragment);
			}
		}
		Molecule3D nextMol = proteinSynthesizer.getProtein();
		if (nextMol!=null && !protMols.contains(nextMol))
			protMols.add(nextMol);

		Molecule3D protein = protMols.stream().reduce((mol1, mol2) -> {
			mol1.addMolecule(mol2);
			return mol1;
			}).get();

		buildBonds(protein, true);

		protMols = new ArrayList<>();
		protMols.add(protein);
		mTypeNameToMoleculeListMap.put(PROTEIN_GROUP, protMols);
	}

	private void buildHetResidues(TreeMap<String,Residue> hetAtomResidueMap) {
		for (String groupName : hetAtomResidueMap.keySet()) {
			Molecule3D fragment = hetAtomResidueMap.get(groupName).getMolecule();
			if (fragment.getAtomAmino(0).equals("HOH")) {
				mTypeNameToMoleculeListMap.putIfAbsent(SOLVENT_GROUP, new ArrayList<>());
				mTypeNameToMoleculeListMap.get(SOLVENT_GROUP).add(fragment);
			} else {
				buildBonds(fragment, false);
				if (mCovalentLigandGroupSet.contains(groupName))
					fragment.setCovalentLigand(true);
				mTypeNameToMoleculeListMap.putIfAbsent(LIGAND_GROUP, new ArrayList<>());
				mTypeNameToMoleculeListMap.get(LIGAND_GROUP).add(fragment);
			}
		}
	}

	private void buildBonds(Molecule3D mol, boolean isProtein) {
		if (mol.getAllAtoms() > 1) {
			TreeMap<Integer,Integer> sequenceToAtomMap = new TreeMap<>();
			for (int atom=0; atom<mol.getAllAtoms(); atom++) {
				int sequence = mol.getAtomSequence(atom);
				if (sequence != -1)
					sequenceToAtomMap.put(sequence, atom);
			}
			// make sure not to duplicate bonds
			TreeSet<Long> existingBondSet = new TreeSet<>();
			for (int bond=0; bond<mol.getAllBonds(); bond++)
				 existingBondSet.add(mol.getBondAtom(0, bond) < mol.getBondAtom(1, bond) ?
							   ((long)mol.getBondAtom(0, bond) << 32) + mol.getBondAtom(1, bond)
							 : ((long)mol.getBondAtom(1, bond) << 32) + mol.getBondAtom(0, bond));

			if (!isProtein)
				addConnections(mol, mTemplateConnectionList, sequenceToAtomMap, existingBondSet);
			else if (!mDetachCovalentLigands) {
				// The residue templates don't include bonds to attached ligands.
				SortedList<int[]> bridges = new SortedList<>(new IntArrayComparator());
				for (int i=0; i<mTemplateConnectionList.size(); i++) {
					int[] pair = mTemplateConnectionList.get(i);
					AtomRecord a = mSerial2AtomRecordMap.get(pair[0]);
					AtomRecord b = mSerial2AtomRecordMap.get(pair[1]);
					if ((a.isHetAtom() || b.isHetAtom()) && !a.getGroupName().equals(b.getGroupName())
					 && a.getCovalentBridgeAtom() != b && b.getCovalentBridgeAtom() != a
					 && !Molecule.isAtomicNoMetal(a.getAtomicNo()) && !Molecule.isAtomicNoMetal(b.getAtomicNo()))
						bridges.add(pair);
				}
				addConnections(mol, bridges, sequenceToAtomMap, existingBondSet);
			}
			try {
				if (!isProtein && mol.getAllBonds() < mol.getAllAtoms()) {    // template records didn't properly cover this molecule
					BondsCalculator.createBonds(mol, true, null);
					for (int bond=0; bond<mol.getAllBonds(); bond++)
						existingBondSet.add(mol.getBondAtom(0, bond) < mol.getBondAtom(1, bond) ?
								  ((long)mol.getBondAtom(0, bond) << 32) + mol.getBondAtom(1, bond)
								: ((long)mol.getBondAtom(1, bond) << 32) + mol.getBondAtom(0, bond));
				}
				addConnections(mol, mNonStandardConnectionList, sequenceToAtomMap, existingBondSet);
				if (!isProtein)
					new BondOrderCalculator(mol).calculateBondOrders();
			}
			catch (Exception e) {
				e.printStackTrace();
			}
		}
	}

	private void addConnections(Molecule3D mol, SortedList<int[]> connections,
								TreeMap<Integer,Integer> sequenceToAtomMap,
								TreeSet<Long> existingBondSet) {
		if (connections.size() != 0) {
			ArrayList<Integer> newBondList = new ArrayList<>();
			for(int i = 0; i<connections.size(); i++) {
				int[] bond = connections.get(i);
				Integer atom1 = sequenceToAtomMap.get(bond[0]);
				Integer atom2 = sequenceToAtomMap.get(bond[1]);
				if (atom1 != null && atom2 != null) {
					long bondID = (atom1 < atom2) ? ((long)atom1 << 32) + atom2 : ((long)atom2 << 32) + atom1;
					if (!existingBondSet.contains(bondID)) {
						existingBondSet.add(bondID);
						double dx = mol.getAtomX(atom1)-mol.getAtomX(atom2);
						if (dx < 4) {
							double dy = mol.getAtomY(atom1)-mol.getAtomY(atom2);
							if (dy < 4) {
								double dz = mol.getAtomZ(atom1)-mol.getAtomZ(atom2);
								if (dz < 4 && dx*dx+dy*dy+dz*dz < 16) {
									int type = mol.isMetalAtom(atom1) || mol.isMetalAtom(atom2) ? Molecule.cBondTypeMetalLigand : Molecule.cBondTypeSingle;
									newBondList.add(mol.addBondNoChecks(atom1, atom2, type));
								}
							}
						}
					}
				}
			}
			ArrayList<Integer> chargeAdaptionList = new ArrayList<>();
			for (int bond : newBondList) {
				// if we add a metal at a position where it would collide with an implicit hydrogen atom,
				// then add a negative charge to prevent the HydrogenAssembler to add a colliding hydrogen!
				int atom1 = mol.getBondAtom(0, bond);
				int atom2 = mol.getBondAtom(1, bond);
				if (mol.isMetalAtom(atom1) && causesHydrogenCollision(mol, atom2, atom1))
					chargeAdaptionList.add(atom2);
				else if (mol.isMetalAtom(atom2) && causesHydrogenCollision(mol, atom1, atom2))
					chargeAdaptionList.add(atom1);
			}
			// we use this delayed method of charge changes to prevent new calculation of helper arrays with every change
			for (int atom : chargeAdaptionList) {
				if (mol.isElectropositive(atom))
					mol.setAtomCharge(atom, mol.getAtomCharge(atom)+1);
				else
					mol.setAtomCharge(atom, mol.getAtomCharge(atom)-1);
			}
		}
	}

	private boolean causesHydrogenCollision(StereoMolecule mol, int rootAtom, int metalAtom) {
		if (mol.getImplicitHydrogens(rootAtom) > 0) {
			mol.ensureHelperArrays(Molecule.cHelperRings);
			ArrayList<Coordinates> coordsList = new HydrogenAssembler(mol).getImplicitHydrogenPositions(rootAtom);
			for (Coordinates ch : coordsList) {
				Coordinates vm = mol.getAtomCoordinates(rootAtom).subC(mol.getAtomCoordinates(metalAtom));
				Coordinates vh = mol.getAtomCoordinates(rootAtom).subC(ch);
				return vm.getAngle(vh) < Math.PI / 5;
			}
		}
		return false;
	}

	private void mergeHappyWaterWithProtein() {
		TreeSet<Integer> happyWaterSet = new TreeSet<>();
		TreeSet<Integer> happyWaterCandidateSet = new TreeSet<>();

		// First we determine happy water as water with at least three protein neighbours and three perfect neighbour angles
		// In addition we determine happy water candidates with just two protein neighbours and a perfect neighbour angle between them
		for (int serial : mSerial2WaterNeighborMap.keySet()) {
			AtomRecord water = mSerial2AtomRecordMap.get(serial);
			AtomRecord[] proteinAndWaterNeighbor = mSerial2WaterNeighborMap.get(serial);

			int proteinNeighborCount = 0;
			for (int i=0; i<proteinAndWaterNeighbor.length; i++)
				if (PROTEIN_GROUP.equals(getAssignedGroup(proteinAndWaterNeighbor[i])))
					proteinNeighborCount++;

			if (proteinNeighborCount < MIN_PROTEIN_NEIGHBOR_COUNT_FOR_HAPPY_WATER)
				continue;

			int perfectAngeCount = getPerfectWaterAngleCount(water, proteinAndWaterNeighbor, false);
			if (proteinNeighborCount >= 3 && perfectAngeCount >= 3)
				happyWaterSet.add(serial);
			else if (proteinNeighborCount == 2 && perfectAngeCount >= 1)
				happyWaterCandidateSet.add(serial);
		}

		// Now we check all candidates, whether they are connected to another candidate or a happy water,
		// in which case we consider them as happy as well.
		for (int serial : happyWaterCandidateSet) {
			AtomRecord water = mSerial2AtomRecordMap.get(serial);
			AtomRecord[] proteinAndWaterNeighbor = mSerial2WaterNeighborMap.get(serial);

			for (int i=0; i<proteinAndWaterNeighbor.length; i++) {
				if ((happyWaterSet.contains(serial) || happyWaterCandidateSet.contains(serial))
				 && getPerfectWaterAngleCount(water, proteinAndWaterNeighbor, true) >= 3) {
					happyWaterSet.add(serial);
					break;
				}
			}
		}

		for (int serial : happyWaterSet)
			reassignGroup(mSerial2AtomRecordMap.get(serial).getGroupName(), PROTEIN_GROUP);
	}

	private int getPerfectWaterAngleCount(AtomRecord water, AtomRecord[] heteroNeighbor, boolean allowWaterAtoms) {
		Coordinates cw = water.getAtomCoordinates();
		Coordinates[] vec = new Coordinates[heteroNeighbor.length];
		for (int i=0; i<heteroNeighbor.length; i++)
			vec[i] = cw.subC(heteroNeighbor[i].getAtomCoordinates());

		int perfectAngleCount = 0;
		for (int i=1; i<heteroNeighbor.length; i++)
			if (allowWaterAtoms || heteroNeighbor[i].getAtomicNo() != 8 || !heteroNeighbor[i].getResName().startsWith("HOH"))
				for (int j=0; j<i; j++)
					if (allowWaterAtoms || heteroNeighbor[j].getAtomicNo() != 8 || !heteroNeighbor[j].getResName().startsWith("HOH"))
						if (WaterInteractionHelper.qualifiesAsWaterAngle(vec[i].getAngle(vec[j])))
							perfectAngleCount++;

		return perfectAngleCount;
	}

	/**
	 * merge atom groups that are connected by a bond
	 */
	private void mergeAtomGroupsByBonds() {
		mCovalentLigandGroupSet = new TreeSet<>();

		TreeSet<Integer> proteinMetalSet = determineProteinMetalSet();

		// Merge atom groups that are connected by a bond
		// unless one of the groups is all water: then move the connected water atom to the other group
		for (int i=0; i<mTemplateConnectionList.size(); i++)
			mergeConnectedGroups(mTemplateConnectionList.get(i), proteinMetalSet);
		for (int i=0; i<mNonStandardConnectionList.size(); i++)
			mergeConnectedGroups(mNonStandardConnectionList.get(i), proteinMetalSet);
	}

	/**
	 * Determine all metal atoms that have at least as many bonds to protein atoms as they
	 * have to ligand atoms. We consider these metal atoms to belong to the protein.
	 * @return set
	 */
	private TreeSet<Integer> determineProteinMetalSet() {
		TreeMap<Integer,TreeSet<Integer>> metalNeighbourMap = new TreeMap<>();
		addMetalNeighbours(mTemplateConnectionList, metalNeighbourMap);
		addMetalNeighbours(mNonStandardConnectionList, metalNeighbourMap);

		TreeSet<Integer> proteinMetalSet = new  TreeSet<>();
		for (int atomIndex : metalNeighbourMap.keySet()) {
			int count = 0;
			for (int neighbourIndex : metalNeighbourMap.get(atomIndex)) {
				String grp = getAssignedGroup(mSerial2AtomRecordMap.get(neighbourIndex));
				if (grp.equals(PROTEIN_GROUP))
					count++;
				else
					count--;
			}
			if (count >= 0)
				proteinMetalSet.add(atomIndex);
		}

		return proteinMetalSet;
	}

	private void addMetalNeighbours(SortedList<int[]> connectionList, TreeMap<Integer,TreeSet<Integer>> metalNeighbourMap) {
		boolean[] isMetal = new boolean[2];
		for (int i=0; i<connectionList.size(); i++) {
			int[] bond = connectionList.get(i);
			for (int j=0; j<2; j++)
				isMetal[j] = Molecule.isAtomicNoMetal(mSerial2AtomRecordMap.get(bond[j]).getAtomicNo());

			for (int j=0; j<2; j++)
				if (isMetal[j] && !isMetal[1-j])
					metalNeighbourMap.computeIfAbsent(bond[j], k -> new TreeSet<>()).add(bond[1-j]);
		}
	}

	private void mergeConnectedGroups(int[] bond, TreeSet<Integer> proteinMetalSet) {
		AtomRecord[] bondAtom = new AtomRecord[2];
		boolean[] isMetal = new boolean[2];
		boolean[] isProteinMetal = new boolean[2];
		String[] grps = new String[2];

		for (int i=0; i<2; i++) {
			bondAtom[i] = mSerial2AtomRecordMap.get(bond[i]);
			grps[i] = getAssignedGroup(bondAtom[i]);
			isMetal[i] = Molecule.isAtomicNoMetal(bondAtom[i].getAtomicNo());
			isProteinMetal[i] = proteinMetalSet.contains(bond[i]);
		}

		//
		if (!grps[0].equals(grps[1])) {

			// Connection between ligand atom and protein atom
			for (int i=0; i<2; i++) {
				if(grps[i].equals(PROTEIN_GROUP)) {
					// If we attach covalent ligands to the protein,
					// then we add the entire ligand group to the protein
					if (!mDetachCovalentLigands || isProteinMetal[1-i]) {
						reassignGroup(grps[1-i], grps[i]);
					}
					else {
						// Mark ligand group as covalently bound
						mCovalentLigandGroupSet.add(grps[1-i]);
						if (!isMetal[i] && !isMetal[1-i]) {
							bondAtom[i].setCovalentBridgeAtom(bondAtom[1-i]);
							bondAtom[1-i].setCovalentBridgeAtom(bondAtom[i]);
						}
					}
					return;
				}
			}

			// Connection between water and ligand atom or other water: join connected water and join with connected ligands
			for (int i=0; i<2; i++) {
				if (grps[i].startsWith("HOH") && !isProteinMetal[1-i]) {
					reassignGroup(grps[i], grps[1-i]);
					return;
				}
			}

			// We want ligand-metal complexes to be returned as one entity
			for (int i=0; i<2; i++) {
				if (!isProteinMetal[0] && !isProteinMetal[1]	// don't join any ligand atoms with protein metals
				 && (isMetal[0] || !isMetal[1])) {				// ligand metals are put into other ligand groups
					reassignGroup(grps[0], grps[1]);
					if (mCovalentLigandGroupSet.contains(grps[0])) {
						mCovalentLigandGroupSet.remove(grps[0]);
						mCovalentLigandGroupSet.add(grps[1]);
					}
				}
			}
		}
	}

	private void reassignGroup(String oldGroup, String newGroup) {
		for (String key : mGroupToReassignedGroupMap.keySet())
			if (oldGroup.equalsIgnoreCase(mGroupToReassignedGroupMap.get(key)))
				mGroupToReassignedGroupMap.put(key, newGroup);

		mGroupToReassignedGroupMap.put(oldGroup, newGroup);
	}

	private String getAssignedGroup(AtomRecord atom) {
		if (!atom.isHetAtom())
			return PROTEIN_GROUP;

		String group = atom.getGroupName();
		String reassignedGroup = mGroupToReassignedGroupMap.get(group);
		return reassignedGroup == null ? group : reassignedGroup;
	}
}
