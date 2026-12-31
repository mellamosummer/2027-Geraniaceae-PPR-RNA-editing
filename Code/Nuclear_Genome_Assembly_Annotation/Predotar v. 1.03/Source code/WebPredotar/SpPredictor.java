
import java.io.*;
import java.util.*;

public class SpPredictor extends Predictor {

        public SpPredictor(String filename) throws IOException {
        
            super(filename);
        
        }

	public void numerize(Sequence seq) throws InvalidSequenceException{
	
		//subclasses must load input layer with appropriate values
                //and throw Exception if sequence cannot be numerized
	
		//based on c-2-21-1 h-2-21-1 n-2-20-1 n-21-40-1
                
                if (seq.length() < 40)
                    throw new InvalidSequenceException(seq,seq.name + " is too short");
		
		for (int i=1; i < 21; i++) {
			inputs[i-1].activation = seq.netCharge(i,1);	
		}
		for (int i=1; i < 21; i++) {
			inputs[i+19].activation = seq.netHydrophobicity(i,1);	
		}
		double[] comp = seq.composition(2,20);
		for (int i=0; i < 20; i++) {
			inputs[i+40].activation = comp[i];	
		}
                comp = seq.composition(21,40);
		for (int i=0; i < 20; i++) {
			inputs[i+60].activation = comp[i];	
		}

	}
        
        public static double predictionToProbability(double prediction) {
        
            double prob;
            
            if (WebPredotar.prediction_mode == WebPredotar.PLANT)
                prob = Math.min(Math.max(-1.8083*Math.pow(prediction,5.0)+0.6614*Math.pow(prediction,4.0)+3.1199*Math.pow(prediction,3.0)-1.9274*Math.pow(prediction,2.0)+0.9525*prediction-0.0044,0.0),1.0);
                
            else
                prob = Math.min(Math.max(-9.6924*Math.pow(prediction,5.0)+22.746*Math.pow(prediction,4.0)-18.747*Math.pow(prediction,3.0)+6.765*Math.pow(prediction,2.0)-0.0882*prediction+0.0067,0.0),1.0);
            return prob;
        }
	
}
